#!/usr/bin/env Rscript
# ============================================================================
# sim_drift_mc.R
#
# Monte Carlo engine for the risk-oriented coupling of measurement uncertainty
# (ISO/TS 20914) and allowable total error TE_a under calibration drift.
#
# Model implemented (units: % and days)
#   E(t) = delta_cal + L_{k(t)} + D(t) + epsilon_t
#   delta_cal ~ N(0, u_cal^2)             constant within a calibration cycle
#   L_{k(t)}  ~ N(0, sigma_lot^2)          piecewise constant lot shift,
#                                           Poisson lot changes at rate lambda_lot
#   epsilon_t ~ N(0, sigma_rep^2)           within-run repeatability
#   D(t): linear    beta * s, s = t mod T_cal
#         diffusion sigma_W * W(s), reset at every calibration
#         jump      compound Poisson, zero-mean normal jumps, reset at each
#                   calibration, rate lambda_jump and jump SD sigma_jump
#
# Daily measurements are placed at the mid-point of each day, s = 0.5,...,T-0.5
# days after calibration, so the phase average of a day grid has mean T_cal/2
# and the cycle-average variance has the exact continuous phase average.  A
# separate "just before recalibration" measurement at phase s = T_cal is also
# simulated for every completed calibration cycle, because the peak risk is a
# boundary quantity rather than a daily-midpoint quantity.  That extra boundary
# group is used for R_peak only; R_mean uses the daily mid-point grid.
#
# The simulation supports the three drift modes.  The CSV deliberately has no
# sigma_W / lambda_jump / sigma_jump columns.  Unless the user supplies them,
# the non-linear modes use the variance-matched mapping documented below, so
# all three modes have the same phase-averaged drift variance and kappa:
#
#   diffusion: sigma_W = beta * sqrt(T_cal / 6)
#              Var_t[D] = sigma_W^2 T_cal / 2 = beta^2 T_cal^2 / 12
#   jump:      lambda_jump = 12/365 per day,
#              sigma_jump = beta * sqrt(T_cal / (6 lambda_jump))
#              Var_t[D] = lambda_jump sigma_jump^2 T_cal / 2
#                        = beta^2 T_cal^2 / 12
#
# Runtime and defaults
#   The low-level simulator .simulate_mc() defaults to N_years = 3, N_pat = 200
#   for a fast smoke test.  The self-contained runnable analysis below uses
#   production defaults (N_years = 1600, N_pat = 50 for the primary run;
#   N_years = 4000, N_pat = 50 for the sodium diffusion/jump checks) so that the
#   Monte Carlo verification of peak risk has useful precision; N_pat = 50 per
#   day times 1600 years is still 29.2 million patient draws per row.  The
#   parameters are exposed at the command line:
#
#     Rscript sim_drift_mc.R --years=50000 --pat=200 --seed=...
#     Rscript sim_drift_mc.R --years=3 --pat=200          # quick smoke test
#     Rscript sim_drift_mc.R --no-mode-checks
#
#   A change of --years or --pat changes the standard errors, as expected.
#   The PRNG seed is fixed, so results are exactly reproducible for fixed
#   arguments.  For --years=50000 the engine processes calibration cycles in
#   batches, so memory use is bounded; runtime, of course, is much longer.
# ============================================================================

# ---------------------------------------------------------------------------
# Utilities
# ---------------------------------------------------------------------------
.script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]),
                                mustWork = FALSE)))
  }
  getwd()
}

.is_scalar_number <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x)
}

.get_cli_value <- function(args, name) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0L) return(NULL)
  sub(paste0("^--", name, "="), "", hit[[length(hit)]])
}

.as_integer_option <- function(x, name, lower = 1L) {
  if (!is.finite(x) || x < lower || x != as.integer(x)) {
    stop(sprintf("--%s must be an integer >= %d.", name, lower),
         call. = FALSE)
  }
  as.integer(x)
}

.as_numeric_option <- function(x, name, lower = 0) {
  if (!is.finite(x) || x < lower) {
    stop(sprintf("--%s must be numeric >= %g.", name, lower), call. = FALSE)
  }
  as.numeric(x)
}

# ---------------------------------------------------------------------------
# Risk helpers
# ---------------------------------------------------------------------------
.risk_normal <- function(mean, sd, TEa) {
  if (length(sd) == 1L && isTRUE(sd == 0)) {
    return(as.numeric(abs(mean) > TEa))
  }
  pnorm((TEa - mean) / sd, lower.tail = FALSE) +
    pnorm((-TEa - mean) / sd)
}

.jump_nmax <- function(mu) {
  if (!is.finite(mu) || mu <= 0) return(0L)
  q <- stats::qpois(1 - 1e-12, mu)
  if (!is.finite(q)) q <- ceiling(mu + 12 * sqrt(mu) + 20)
  as.integer(max(10L, min(200000L, ceiling(q) + 20L)))
}

.risk_peak_mode <- function(T_eval, drift, sigma_rep, sigma_lot, u_cal, TEa) {
  sigma_tot <- sqrt(sigma_rep^2 + sigma_lot^2 + u_cal^2)
  switch(
    drift$drift_mode,
    linear = .risk_normal(drift$beta_lin * T_eval, sigma_tot, TEa),
    diffusion = .risk_normal(0, sqrt(sigma_tot^2 + drift$sigma_W^2 * T_eval),
                             TEa),
    jump = {
      mu <- drift$lambda_jump * T_eval
      if (drift$lambda_jump <= 0 || drift$sigma_jump == 0) {
        .risk_normal(0, sigma_tot, TEa)
      } else {
        nmax <- .jump_nmax(mu)
        n <- 0:nmax
        sum(stats::dpois(n, mu) *
              .risk_normal(rep(0, length(n)),
                           sqrt(sigma_tot^2 + n * drift$sigma_jump^2), TEa))
      }
    }
  )
}

.risk_mean_mode <- function(T_cal, drift, sigma_rep, sigma_lot, u_cal, TEa) {
  sigma_tot <- sqrt(sigma_rep^2 + sigma_lot^2 + u_cal^2)
  integrand <- switch(
    drift$drift_mode,
    linear = function(s) .risk_normal(drift$beta_lin * s, sigma_tot, TEa),
    diffusion = function(s) {
      .risk_normal(0, sqrt(sigma_tot^2 + drift$sigma_W^2 * s), TEa)
    },
    jump = function(s) {
      # integrate() may pass a vector of phases, so vectorise over s.
      vapply(s, function(si) {
        mu <- drift$lambda_jump * si
        if (drift$lambda_jump <= 0 || drift$sigma_jump == 0) {
          return(.risk_normal(0, sigma_tot, TEa))
        }
        nmax <- .jump_nmax(mu)
        n <- 0:nmax
        sum(stats::dpois(n, mu) *
              .risk_normal(rep(0, length(n)),
                           sqrt(sigma_tot^2 + n * drift$sigma_jump^2), TEa))
      }, numeric(1L))
    }
  )
  value <- integrate(
    integrand, lower = 0, upper = T_cal,
    rel.tol = 1e-9, abs.tol = 1e-12, subdivisions = 300L,
    stop.on.error = TRUE
  )$value
  value / T_cal
}

# Resolve the drift parameters of one row for the requested regime.
.resolve_sim_drift <- function(p, drift_mode,
                               lambda_jump = 12 / 365,
                               sigma_W = NULL, sigma_jump = NULL) {
  T_cal <- as.numeric(p$T_cal)
  beta <- as.numeric(p$drift_beta)
  if (!(drift_mode %in% c("linear", "diffusion", "jump"))) {
    stop("drift_mode must be 'linear', 'diffusion' or 'jump'.",
         call. = FALSE)
  }
  if (drift_mode == "linear") {
    return(list(
      drift_mode = "linear", beta_lin = beta, sigma_W = 0,
      lambda_jump = 0, sigma_jump = 0, T_cal = T_cal,
      v_D = beta^2 * T_cal^2 / 12,
      mean_D = beta * T_cal / 2,
      process_note = "deterministic linear drift beta*s"
    ))
  }
  if (drift_mode == "diffusion") {
    if (is.null(sigma_W)) sigma_W <- beta * sqrt(T_cal / 6)
    if (!.is_scalar_number(sigma_W) || sigma_W < 0) {
      stop("sigma_W must be a finite non-negative scalar.", call. = FALSE)
    }
    return(list(
      drift_mode = "diffusion", beta_lin = 0, sigma_W = sigma_W,
      lambda_jump = 0, sigma_jump = 0, T_cal = T_cal,
      v_D = sigma_W^2 * T_cal / 2,
      mean_D = 0,
      process_note = sprintf(
        "Brownian diffusion, sigma_W = %.6g %% sqrt(day), variance-matched to the linear phase variance",
        sigma_W
      )
    ))
  }
  # jump
  if (!.is_scalar_number(lambda_jump) || lambda_jump < 0) {
    stop("lambda_jump must be a finite non-negative scalar.", call. = FALSE)
  }
  if (is.null(sigma_jump)) {
    sigma_jump <- if (lambda_jump > 0) {
      beta * sqrt(T_cal / (6 * lambda_jump))
    } else {
      0
    }
  }
  if (!.is_scalar_number(sigma_jump) || sigma_jump < 0) {
    stop("sigma_jump must be a finite non-negative scalar.", call. = FALSE)
  }
  list(
    drift_mode = "jump", beta_lin = 0, sigma_W = 0,
    lambda_jump = lambda_jump, sigma_jump = sigma_jump, T_cal = T_cal,
    v_D = lambda_jump * sigma_jump^2 * T_cal / 2,
    mean_D = 0,
    process_note = sprintf(
      "compound Poisson jumps, lambda_jump = %.6g per day, sigma_jump = %.6g %%, variance-matched to the linear phase variance",
      lambda_jump, sigma_jump
    )
  )
}

# Cumulative sum that restarts for each contiguous cycle segment.
.cumsum_by_cycle <- function(x, cycle) {
  n <- length(x)
  if (n == 0L) return(numeric(0))
  cs <- cumsum(x)
  starts <- c(TRUE, cycle[-1L] != cycle[-n])
  start_idx <- which(starts)
  run_lengths <- diff(c(start_idx, n + 1L))
  offsets <- rep(c(0, cs[start_idx[-1L] - 1L]), times = run_lengths)
  cs - offsets
}

# Simulate sums of zero-mean normal jumps over consecutive intervals of
# lengths dt with homogeneous jump rate 'rate'.  Each interval gets a
# Poisson number of jumps and the sum of their normal sizes.
.compound_poisson_interval_sums <- function(dt, rate, sigma_jump) {
  n <- length(dt)
  if (n == 0L) return(numeric(0))
  if (rate <= 0 || sigma_jump == 0) return(numeric(n))
  counts <- stats::rpois(n, rate * dt)
  total <- sum(counts)
  sums <- numeric(n)
  if (total > 0L) {
    jumps <- stats::rnorm(total, 0, sigma_jump)
    idx <- rep.int(seq_len(n), counts)
    rs <- rowsum(jumps, idx, reorder = FALSE)
    sums[as.integer(rownames(rs))] <- rs[, 1L]
  }
  sums
}

# Simulate N_pat patient replicates for each of a vector of systematic target
# shifts Delta.  Returns the empirical risk (fraction outside +/- TEa), the
# sum of squared epsilon draws, the sum of epsilon draws, and the number of
# patient draws.  The draws are made in chunks to bound memory.
.draw_patient_risk <- function(Delta, N_pat, sigma_rep, TEa,
                               chunk_target = 5e6) {
  n <- length(Delta)
  if (n == 0L) {
    return(list(risk = numeric(0), sum_eps2 = 0, sum_eps = 0, n_eps = 0))
  }
  risk <- numeric(n)
  sum_eps2 <- 0
  sum_eps <- 0
  chunk <- max(1L, as.integer(floor(chunk_target / N_pat)))
  starts <- seq.int(1L, n, by = chunk)
  for (s in starts) {
    e <- min(n, s + chunk - 1L)
    m <- e - s + 1L
    eps <- matrix(stats::rnorm(m * N_pat, 0, sigma_rep),
                  nrow = m, ncol = N_pat)
    # |Delta + eps| > TEa iff eps > TEa - Delta or eps < -TEa - Delta.
    # Comparing directly avoids forming and abs()-ing another m x N_pat matrix.
    hi <- TEa - Delta[s:e]
    lo <- -TEa - Delta[s:e]
    risk[s:e] <- (rowSums(eps > hi) + rowSums(eps < lo)) / N_pat
    sum_eps2 <- sum_eps2 + sum(eps^2)
    sum_eps <- sum_eps + sum(eps)
  }
  list(risk = risk, sum_eps2 = sum_eps2, sum_eps = sum_eps,
       n_eps = n * N_pat)
}

# ---------------------------------------------------------------------------
# Monte Carlo simulator
#
# N_years : virtual years (365 days each); calibration cycles are continuous
#           across year boundaries.  Default 3 for a quick smoke test; pass a
#           larger value for precision.  A final partial cycle is included in
#           the daily risks but not as a peak boundary.
# N_pat   : simulated patient replicates per day (and per peak boundary).
# ---------------------------------------------------------------------------
.simulate_mc <- function(p, drift_mode = "linear",
                         N_years = 3, N_pat = 200,
                         seed = NULL, lambda_lot = 12 / 365,
                         lambda_jump = 12 / 365,
                         sigma_W = NULL, sigma_jump = NULL,
                         return_profile = FALSE,
                         max_days_per_batch = 100000L) {
  if (!.is_scalar_number(N_years) || N_years <= 0) {
    stop("N_years must be positive.", call. = FALSE)
  }
  if (!.is_scalar_number(N_pat) || N_pat < 1 || N_pat != as.integer(N_pat)) {
    stop("N_pat must be an integer >= 1.", call. = FALSE)
  }
  if (!.is_scalar_number(lambda_lot) || lambda_lot < 0) {
    stop("lambda_lot must be a non-negative scalar.", call. = FALSE)
  }
  if (!.is_scalar_number(max_days_per_batch) ||
      max_days_per_batch < 1) {
    stop("max_days_per_batch must be positive.", call. = FALSE)
  }
  N_pat <- as.integer(N_pat)
  max_days_per_batch <- as.integer(max_days_per_batch)

  T_cal_real <- as.numeric(p$T_cal)
  T_cal <- as.integer(round(T_cal_real))
  if (abs(T_cal_real - T_cal) > 1e-8) {
    stop("sim_drift_mc.R currently requires integer T_cal in days (the supplied table satisfies this).",
         call. = FALSE)
  }
  sigma_rep <- as.numeric(p$sigma_rep)
  sigma_lot <- as.numeric(p$sigma_lot)
  u_cal <- as.numeric(p$u_cal)
  TEa <- as.numeric(p$TE_a)

  drift <- .resolve_sim_drift(
    p, drift_mode = drift_mode, lambda_jump = lambda_jump,
    sigma_W = sigma_W, sigma_jump = sigma_jump
  )
  sigma_tot <- sqrt(sigma_rep^2 + sigma_lot^2 + u_cal^2)
  u_Rw_theory <- sqrt(sigma_rep^2 + sigma_lot^2 + drift$v_D)
  u_bias_theory <- drift$mean_D
  u_c_theory <- sqrt(u_cal^2 + u_Rw_theory^2 + u_bias_theory^2)
  kappa_theory <- (sigma_lot^2 + drift$v_D) / u_Rw_theory^2
  R_peak_analytic <- .risk_peak_mode(
    T_cal, drift, sigma_rep, sigma_lot, u_cal, TEa
  )
  R_mean_analytic <- .risk_mean_mode(
    T_cal, drift, sigma_rep, sigma_lot, u_cal, TEa
  )

  n_days_total <- as.integer(round(N_years * 365))
  if (n_days_total < 1L) stop("N_years is too small.", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)

  # ---- accumulators -------------------------------------------------------
  sum_risk_days <- 0
  sum_risk_peak <- 0
  n_days_risk <- 0L
  n_peaks <- 0L
  sum_D <- 0
  sum_D2 <- 0
  sum_delta_days <- 0
  sum_eps2 <- 0
  sum_eps <- 0
  n_eps <- 0
  sum_E <- 0
  n_E <- 0
  sum_L_day <- 0
  sum_L2_day <- 0
  sum_L_lot <- 0
  sum_L2_lot <- 0
  n_lots <- 0L
  profile_sum <- numeric(T_cal)
  profile_n <- integer(T_cal)

  # Initial reagent lot at t = 0.  New lots are introduced at Poisson times.
  current_L <- stats::rnorm(1L, 0, sigma_lot)
  sum_L_lot <- current_L
  sum_L2_lot <- current_L^2
  n_lots <- 1L

  cycles_per_batch <- max(1L, as.integer(floor(max_days_per_batch / T_cal)))
  n_days_done <- 0L

  while (n_days_done < n_days_total) {
    remaining <- n_days_total - n_days_done
    days_this <- min(as.integer(cycles_per_batch * T_cal), remaining)
    batch_start_time <- as.numeric(n_days_done)
    full_cycles_this <- as.integer(floor(days_this / T_cal))
    cycles_this <- as.integer(ceiling(days_this / T_cal))
    day_local <- 0:(days_this - 1L)
    phase <- (day_local %% T_cal) + 0.5
    cycle_local <- day_local %/% T_cal
    cycle_start <- phase == 0.5

    # ---- reagent lots: continuous-time Poisson changes, state carried -----
    n_events <- if (lambda_lot > 0) {
      stats::rpois(1L, lambda_lot * days_this)
    } else 0L
    if (n_events > 0L) {
      event_times <- batch_start_time +
        sort(stats::runif(n_events, 0, days_this))
      event_L <- stats::rnorm(n_events, 0, sigma_lot)
    } else {
      event_times <- numeric(0)
      event_L <- numeric(0)
    }

    peak_times <- if (full_cycles_this > 0L) {
      batch_start_time + (seq_len(full_cycles_this)) * T_cal
    } else {
      numeric(0)
    }
    meas_times <- c(batch_start_time + day_local + 0.5, peak_times)
    state_vals <- c(current_L, event_L)
    interval_index <- findInterval(meas_times, event_times) + 1L
    L_meas <- state_vals[interval_index]
    L_day <- L_meas[seq_len(days_this)]
    L_peak <- if (length(peak_times) > 0L) {
      L_meas[(days_this + 1L):(days_this + full_cycles_this)]
    } else {
      numeric(0)
    }
    if (n_events > 0L) {
      current_L <- state_vals[length(state_vals)]
      sum_L_lot <- sum_L_lot + sum(event_L)
      sum_L2_lot <- sum_L2_lot + sum(event_L^2)
      n_lots <- n_lots + n_events
    }

    # ---- calibration uncertainty: one draw per cycle ----------------------
    delta_cycles <- stats::rnorm(cycles_this, 0, u_cal)
    delta_day <- delta_cycles[cycle_local + 1L]
    delta_peak <- if (full_cycles_this > 0L) {
      delta_cycles[seq_len(full_cycles_this)]
    } else {
      numeric(0)
    }

    # ---- drift ------------------------------------------------------------
    if (drift_mode == "linear") {
      D_day <- drift$beta_lin * phase
      D_peak <- rep(drift$beta_lin * T_cal, full_cycles_this)
    } else if (drift_mode == "diffusion") {
      inc_sd <- drift$sigma_W * sqrt(ifelse(cycle_start, 0.5, 1))
      D_day <- .cumsum_by_cycle(
        stats::rnorm(days_this, 0, inc_sd), cycle_local
      )
      D_peak <- if (full_cycles_this > 0L) {
        D_day[(seq_len(full_cycles_this)) * T_cal] +
          stats::rnorm(full_cycles_this, 0, drift$sigma_W * sqrt(0.5))
      } else {
        numeric(0)
      }
    } else {
      # jump mode: intervals between mid-points are 0.5, 1, ..., 1 days;
      # the final peak interval from T-0.5 to T is another 0.5-day interval.
      dt_day <- ifelse(cycle_start, 0.5, 1)
      jump_day <- .compound_poisson_interval_sums(
        dt_day, drift$lambda_jump, drift$sigma_jump
      )
      D_day <- .cumsum_by_cycle(jump_day, cycle_local)
      peak_jump <- if (full_cycles_this > 0L) {
        .compound_poisson_interval_sums(
          rep(0.5, full_cycles_this), drift$lambda_jump, drift$sigma_jump
        )
      } else {
        numeric(0)
      }
      D_peak <- if (full_cycles_this > 0L) {
        D_day[(seq_len(full_cycles_this)) * T_cal] + peak_jump
      } else {
        numeric(0)
      }
    }

    Delta_day <- delta_day + L_day + D_day
    Delta_peak <- if (full_cycles_this > 0L) {
      delta_peak + L_peak + D_peak
    } else {
      numeric(0)
    }

    # ---- accumulators for metrological recovery ---------------------------
    sum_D <- sum_D + sum(D_day)
    sum_D2 <- sum_D2 + sum(D_day^2)
    sum_delta_days <- sum_delta_days + sum(Delta_day)
    sum_L_day <- sum_L_day + sum(L_day)
    sum_L2_day <- sum_L2_day + sum(L_day^2)

    # ---- empirical daily patient risk -------------------------------------
    daily_fit <- .draw_patient_risk(Delta_day, N_pat, sigma_rep, TEa)
    risk_day <- daily_fit$risk
    sum_risk_days <- sum_risk_days + sum(risk_day)
    n_days_risk <- n_days_risk + days_this
    sum_eps2 <- sum_eps2 + daily_fit$sum_eps2
    sum_eps <- sum_eps + daily_fit$sum_eps
    n_eps <- n_eps + daily_fit$n_eps
    sum_E <- sum_E + N_pat * sum(Delta_day) + daily_fit$sum_eps
    n_E <- n_E + N_pat * days_this

    if (isTRUE(return_profile)) {
      phase_index <- (day_local %% T_cal) + 1L
      rs <- rowsum(risk_day, phase_index, reorder = TRUE)
      gidx <- as.integer(rownames(rs))
      profile_sum[gidx] <- profile_sum[gidx] + rs[, 1L]
      profile_n <- profile_n + tabulate(phase_index, nbins = T_cal)
    }

    # ---- empirical just-before-recalibration peak risk -------------------
    if (full_cycles_this > 0L) {
      peak_fit <- .draw_patient_risk(Delta_peak, N_pat, sigma_rep, TEa)
      sum_risk_peak <- sum_risk_peak + sum(peak_fit$risk)
      n_peaks <- n_peaks + full_cycles_this
    }

    n_days_done <- n_days_done + days_this
  }

  # ---- recover metrological statistics -----------------------------------
  sigma_rep_est <- sqrt(sum_eps2 / n_eps)
  mean_L_lot <- sum_L_lot / n_lots
  # Sample variance of all lot draws from the accumulated sums (one initial
  # lot plus every newly drawn lot).  The zero-mean prior is used only when
  # no lot change occurred, so a single draw still gives a variance estimate.
  var_L_lot <- if (n_lots > 1L) {
    (sum_L2_lot - n_lots * mean_L_lot^2) / (n_lots - 1)
  } else {
    sum_L2_lot / n_lots
  }
  sigma_lot_est <- sqrt(max(0, var_L_lot))
  mean_L_day <- sum_L_day / n_days_risk
  sigma_lot_daily_est <- sqrt(max(
    0, (sum_L2_day - n_days_risk * mean_L_day^2) / max(1, n_days_risk - 1)
  ))

  mean_D_est <- sum_D / n_days_risk
  varD_est <- sum_D2 / n_days_risk - mean_D_est^2
  mean_delta_est <- sum_delta_days / n_days_risk
  mean_E_est <- sum_E / n_E
  u_Rw_est <- sqrt(sigma_rep_est^2 + sigma_lot_est^2 + varD_est)
  u_bias_est <- mean_E_est
  u_c_est <- sqrt(u_cal^2 + u_Rw_est^2 + u_bias_est^2)
  kappa_est <- (sigma_lot_est^2 + varD_est) / u_Rw_est^2

  R_peak_empirical <- if (n_peaks > 0L) sum_risk_peak / n_peaks else NA_real_
  R_mean_empirical <- sum_risk_days / n_days_risk

  profile <- NULL
  if (isTRUE(return_profile)) {
    profile <- data.frame(
      phase = seq(0.5, T_cal - 0.5, by = 1),
      risk = profile_sum / pmax(profile_n, 1L),
      n = profile_n,
      stringsAsFactors = FALSE
    )
  }

  list(
    N_years = N_years, N_pat = N_pat, T_cal = T_cal,
    n_days = n_days_risk, n_peaks = n_peaks, n_lots = n_lots,
    drift_mode = drift_mode, drift = drift,
    sigma_rep_est = sigma_rep_est,
    sigma_lot_est = sigma_lot_est,
    sigma_lot_daily_est = sigma_lot_daily_est,
    u_Rw_est = u_Rw_est, u_bias_est = u_bias_est,
    mean_E_est = mean_E_est, mean_delta_est = mean_delta_est,
    u_c_est = u_c_est, kappa_est = kappa_est,
    varD_est = varD_est, meanD_est = mean_D_est,
    sdD_est = sqrt(max(0, varD_est)),
    R_peak_empirical = R_peak_empirical,
    R_mean_empirical = R_mean_empirical,
    R_peak_analytic = R_peak_analytic,
    R_mean_analytic = R_mean_analytic,
    v_D_theory = drift$v_D,
    meanD_theory = drift$mean_D,
    u_Rw_theory = u_Rw_theory,
    u_bias_theory = u_bias_theory,
    u_c_theory = u_c_theory,
    kappa_theory = kappa_theory,
    sigma_tot = sigma_tot,
    sigma_lot_input = sigma_lot,
    sigma_rep_input = sigma_rep,
    u_cal_input = u_cal,
    TE_a = TEa,
    beta = as.numeric(p$drift_beta),
    profile = profile
  )
}

# ---------------------------------------------------------------------------
# Verification row and formatting helpers
# ---------------------------------------------------------------------------
# Public convenience wrapper around the engine.  The low-level defaults
# (N_years = 3, N_pat = 200) are the fast smoke-test defaults; the command-line
# driver below uses precision-oriented defaults.
simulate_mc <- function(...) .simulate_mc(...)

.rel_error <- function(est, target) {
  ifelse(abs(target) > .Machine$double.eps^0.5,
         abs(est - target) / abs(target), NA_real_)
}

.verification_row <- function(fit, p, row_index, mode_index,
                              peak_rel_floor = 0.02,
                              mean_rel_floor = 0.01) {
  peak_abs <- abs(fit$R_peak_empirical - fit$R_peak_analytic)
  peak_rel <- ifelse(fit$R_peak_analytic >= peak_rel_floor,
                     peak_abs / fit$R_peak_analytic, NA_real_)
  mean_abs <- abs(fit$R_mean_empirical - fit$R_mean_analytic)
  mean_rel <- ifelse(fit$R_mean_analytic >= mean_rel_floor,
                     mean_abs / fit$R_mean_analytic, NA_real_)
  data.frame(
    analyte = p$analyte, scenario = p$scenario,
    drift_mode = fit$drift_mode,
    N_years = fit$N_years, N_pat = fit$N_pat,
    n_days = fit$n_days, n_peaks = fit$n_peaks,
    n_lots = fit$n_lots,
    kappa_theory = fit$kappa_theory,
    kappa_est = fit$kappa_est,
    kappa_abs_err = abs(fit$kappa_est - fit$kappa_theory),
    varD_theory = fit$v_D_theory,
    varD_est = fit$varD_est,
    varD_rel_err = .rel_error(fit$varD_est, fit$v_D_theory),
    meanD_theory = fit$meanD_theory,
    meanD_est = fit$meanD_est,
    meanD_abs_err = abs(fit$meanD_est - fit$meanD_theory),
    meanD_rel_err = .rel_error(fit$meanD_est, fit$meanD_theory),
    sigma_rep_est = fit$sigma_rep_est,
    sigma_rep_rel_err = abs(fit$sigma_rep_est - fit$sigma_rep_input) /
      fit$sigma_rep_input,
    sigma_lot_est = fit$sigma_lot_est,
    sigma_lot_rel_err = abs(fit$sigma_lot_est - fit$sigma_lot_input) /
      fit$sigma_lot_input,
    u_Rw_theory = fit$u_Rw_theory,
    u_Rw_est = fit$u_Rw_est,
    u_Rw_rel_err = .rel_error(fit$u_Rw_est, fit$u_Rw_theory),
    u_bias_theory = fit$u_bias_theory,
    u_bias_est = fit$u_bias_est,
    mean_delta_est = fit$mean_delta_est,
    u_c_theory = fit$u_c_theory,
    u_c_est = fit$u_c_est,
    u_c_rel_err = .rel_error(fit$u_c_est, fit$u_c_theory),
    R_peak_empirical = fit$R_peak_empirical,
    R_peak_analytic = fit$R_peak_analytic,
    peak_abs_err = peak_abs,
    peak_rel_err = peak_rel,
    R_mean_empirical = fit$R_mean_empirical,
    R_mean_analytic = fit$R_mean_analytic,
    mean_abs_err = mean_abs,
    mean_rel_err = mean_rel,
    U_over_TEa = 2 * fit$u_c_est / fit$TE_a,
    blind_spot_flag = (2 * fit$u_c_est <= fit$TE_a) &&
      (fit$R_peak_empirical > 0.05),
    row_index = row_index, mode_index = mode_index,
    stringsAsFactors = FALSE
  )
}

.max_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) NA_real_ else max(x)
}

# A tiny assertion helper with a useful message.
.assert_less <- function(value, tolerance, label) {
  if (!is.finite(value) || value > tolerance) {
    stop(sprintf("Precision assertion failed: %s = %.6g (tolerance %.6g).",
                 label, value, tolerance), call. = FALSE)
  }
  invisible(TRUE)
}

# ===========================================================================
# COMMAND-LINE OPTIONS
# ===========================================================================
args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("--help", "-h"))) {
  cat("Usage: Rscript sim_drift_mc.R [options]\n")
  cat("  --years=N          virtual years for the primary linear run (default 1600)\n")
  cat("  --pat=N            patient replicates per day (default 50)\n")
  cat("  --seed=N           PRNG seed (default 20261227)\n")
  cat("  --max-days=N       max days per path batch (default 100000)\n")
  cat("  --lambda-lot=X     reagent lot-change rate per day (default 12/365)\n")
  cat("  --lambda-jump=X    jump rate per day for diffusion/jump mode checks (default 12/365)\n")
  cat("  --sigma-w=X        optional fixed diffusion coefficient; default is variance-matched per row\n")
  cat("  --sigma-jump=X     optional fixed jump SD; default is variance-matched per row\n")
  cat("  --mode-check-years=N  years for sodium-problematic diffusion/jump checks (default 4000)\n")
  cat("  --mode-check-pat=N    patients per day for mode checks (default 50)\n")
  cat("  --no-mode-checks   skip the diffusion/jump mode checks\n")
  cat("Pass --years=3 --pat=200 --no-mode-checks for the minimal smoke test; pass --years=50000 for the long run.\n")
  quit(status = 0L)
}

DEFAULT_YEARS <- 1600
DEFAULT_PAT <- 50L
DEFAULT_MODE_CHECK_YEARS <- 4000
DEFAULT_MODE_CHECK_PAT <- 50L
DEFAULT_SEED <- 20261227L
DEFAULT_LAMBDA_LOT <- 12 / 365
DEFAULT_LAMBDA_JUMP <- 12 / 365

N_years <- DEFAULT_YEARS
N_pat <- DEFAULT_PAT
seed <- DEFAULT_SEED
max_days <- 100000L
lambda_lot <- DEFAULT_LAMBDA_LOT
lambda_jump <- DEFAULT_LAMBDA_JUMP
sigma_W_override <- NULL
sigma_jump_override <- NULL
mode_check_years <- DEFAULT_MODE_CHECK_YEARS
mode_check_pat <- DEFAULT_MODE_CHECK_PAT
run_mode_checks <- TRUE

v <- .get_cli_value(args, "years")
if (!is.null(v)) N_years <- .as_numeric_option(as.numeric(v), "years")
v <- .get_cli_value(args, "pat")
if (!is.null(v)) N_pat <- .as_integer_option(as.numeric(v), "pat")
v <- .get_cli_value(args, "seed")
if (!is.null(v)) seed <- .as_integer_option(as.numeric(v), "seed")
v <- .get_cli_value(args, "max-days")
if (!is.null(v)) max_days <- .as_integer_option(as.numeric(v), "max-days")
v <- .get_cli_value(args, "lambda-lot")
if (!is.null(v)) {
  lambda_lot <- .as_numeric_option(as.numeric(v), "lambda-lot")
}
v <- .get_cli_value(args, "lambda-jump")
if (!is.null(v)) {
  lambda_jump <- .as_numeric_option(as.numeric(v), "lambda-jump")
}
v <- .get_cli_value(args, "sigma-w")
if (!is.null(v)) sigma_W_override <- .as_numeric_option(as.numeric(v), "sigma-w")
v <- .get_cli_value(args, "sigma-jump")
if (!is.null(v)) {
  sigma_jump_override <- .as_numeric_option(as.numeric(v), "sigma-jump")
}
v <- .get_cli_value(args, "mode-check-years")
if (!is.null(v)) {
  mode_check_years <- .as_numeric_option(as.numeric(v), "mode-check-years")
}
v <- .get_cli_value(args, "mode-check-pat")
if (!is.null(v)) {
  mode_check_pat <- .as_integer_option(as.numeric(v), "mode-check-pat")
}
if ("--no-mode-checks" %in% args) run_mode_checks <- FALSE

if (!is.finite(N_years) || N_years <= 0) {
  stop("N_years must be positive.", call. = FALSE)
}
if (!is.finite(mode_check_years) || mode_check_years <= 0) {
  if (run_mode_checks) stop("mode-check-years must be positive.", call. = FALSE)
}

# Precision assertions are enforced for production-length runs.  Low-year runs
# remain useful as smoke tests and still write outputs, but their relative
# errors are dominated by Monte Carlo noise; in that case we print the errors
# and skip the hard assertions rather than aborting.
assertions_enabled <- (N_years >= 200) &&
  (!run_mode_checks || mode_check_years >= 1000)

# ===========================================================================
# READ PARAMETERS
# ===========================================================================
params_candidates <- unique(c(
  file.path(.script_dir(), "params_analytes.csv"),
  file.path(getwd(), "params_analytes.csv")
))
params_path <- params_candidates[file.exists(params_candidates)]
if (length(params_path) == 0L) {
  stop(sprintf(
    "Cannot find params_analytes.csv in: %s",
    paste(params_candidates, collapse = " or ")
  ), call. = FALSE)
}
params_path <- params_path[[1L]]
out_dir <- dirname(params_path)

params <- read.csv(
  params_path, stringsAsFactors = FALSE, fileEncoding = "UTF-8",
  check.names = FALSE
)
required_columns <- c(
  "analyte", "scenario", "sigma_level", "u_cal", "sigma_rep",
  "sigma_lot", "TE_a", "MAu", "drift_beta", "T_cal", "source_note"
)
missing_columns <- setdiff(required_columns, names(params))
if (length(missing_columns) > 0L) {
  stop(sprintf("Missing required CSV columns: %s",
               paste(missing_columns, collapse = ", ")), call. = FALSE)
}
if (nrow(params) != 15L) {
  warning(sprintf("Expected 15 parameter rows, found %d; continuing.",
                  nrow(params)), call. = FALSE)
}

alpha_target <- 0.05
peak_rel_floor <- 0.02
mean_rel_floor <- 0.01
t_start <- proc.time()[["elapsed"]]

# ===========================================================================
# PRIMARY RUN: linear drift, all 15 rows
# ===========================================================================
na_prob_idx <- which(params$analyte == "Sodium (Na)" &
                       params$scenario == "problematic")
if (length(na_prob_idx) == 0L) {
  stop("Sodium problematic row not found; cannot build the required figure.",
       call. = FALSE)
}
na_prob_idx <- na_prob_idx[[1L]]

primary_fits <- vector("list", nrow(params))
primary_ver <- vector("list", nrow(params))
profile_fit <- NULL

cat("=== Drift-risk Monte Carlo ===\n")
cat(sprintf(
  "N_years = %.0f, N_pat = %d, seed = %d, lambda_lot = %.6f/day, max_days_per_batch = %d\n",
  N_years, as.integer(N_pat), as.integer(seed), lambda_lot, max_days
))
cat("Primary drift mode: linear (15 rows); non-linear modes are checked separately.\n")
cat(sprintf(
  "Analytical defaults for non-linear checks: lambda_jump = %.6f/day; sigma_W and sigma_jump are variance-matched unless overridden.\n",
  lambda_jump
))
if (!isTRUE(assertions_enabled)) {
  cat("Low-year smoke mode: precision assertions will be reported but not enforced.\n")
}

for (i in seq_len(nrow(params))) {
  p <- params[i, , drop = FALSE]
  row_seed <- as.integer(seed + 1009L * i)
  fit <- .simulate_mc(
    p, drift_mode = "linear", N_years = N_years, N_pat = N_pat,
    seed = row_seed, lambda_lot = lambda_lot,
    return_profile = (i == na_prob_idx),
    max_days_per_batch = max_days
  )
  primary_fits[[i]] <- fit
  if (i == na_prob_idx) profile_fit <- fit
  primary_ver[[i]] <- .verification_row(
    fit, p, row_index = i, mode_index = 1L,
    peak_rel_floor = peak_rel_floor,
    mean_rel_floor = mean_rel_floor
  )
}
verification_primary <- do.call(rbind, primary_ver)

# Required mc_results.csv columns exactly.
primary_results <- do.call(rbind, lapply(seq_len(nrow(params)), function(i) {
  fit <- primary_fits[[i]]
  p <- params[i, , drop = FALSE]
  data.frame(
    analyte = p$analyte,
    scenario = p$scenario,
    drift_mode = fit$drift_mode,
    kappa = fit$kappa_theory,
    u_Rw_est = fit$u_Rw_est,
    u_c_est = fit$u_c_est,
    R_peak_empirical = fit$R_peak_empirical,
    R_peak_analytical = fit$R_peak_analytic,
    R_mean_empirical = fit$R_mean_empirical,
    R_mean_analytical = fit$R_mean_analytic,
    U_over_TEa = 2 * fit$u_c_est / fit$TE_a,
    blind_spot_flag = (2 * fit$u_c_est <= fit$TE_a) &&
      (fit$R_peak_empirical > alpha_target),
    stringsAsFactors = FALSE
  )
}))

# ===========================================================================
# MODE CHECKS: diffusion and jump for the sodium problematic row
# ===========================================================================
mode_results <- NULL
verification_mode <- NULL
if (isTRUE(run_mode_checks)) {
  p <- params[na_prob_idx, , drop = FALSE]
  mode_results <- vector("list", 2L)
  verification_mode <- vector("list", 2L)
  mode_names <- c("diffusion", "jump")
  for (m in seq_along(mode_names)) {
    mode <- mode_names[[m]]
    mode_seed <- as.integer(seed + 500000L + 10007L * m + 37L * na_prob_idx)
    fit <- .simulate_mc(
      p, drift_mode = mode, N_years = mode_check_years,
      N_pat = mode_check_pat, seed = mode_seed,
      lambda_lot = lambda_lot, lambda_jump = lambda_jump,
      sigma_W = sigma_W_override, sigma_jump = sigma_jump_override,
      return_profile = FALSE, max_days_per_batch = max_days
    )
    mode_results[[m]] <- data.frame(
      analyte = p$analyte, scenario = p$scenario,
      drift_mode = fit$drift_mode,
      kappa = fit$kappa_theory,
      u_Rw_est = fit$u_Rw_est, u_c_est = fit$u_c_est,
      R_peak_empirical = fit$R_peak_empirical,
      R_peak_analytical = fit$R_peak_analytic,
      R_mean_empirical = fit$R_mean_empirical,
      R_mean_analytical = fit$R_mean_analytic,
      U_over_TEa = 2 * fit$u_c_est / fit$TE_a,
      blind_spot_flag = (2 * fit$u_c_est <= fit$TE_a) &&
        (fit$R_peak_empirical > alpha_target),
      stringsAsFactors = FALSE
    )
    verification_mode[[m]] <- .verification_row(
      fit, p, row_index = na_prob_idx, mode_index = m + 1L,
      peak_rel_floor = 0.005, mean_rel_floor = 0.001
    )
    rm(fit)
  }
  mode_results <- do.call(rbind, mode_results)
  verification_mode <- do.call(rbind, verification_mode)
}

verification <- rbind(
  verification_primary,
  if (!is.null(verification_mode)) verification_mode else NULL
)

# Use the primary results in console summaries; mode checks separately.
ver_primary <- verification_primary

# ---- console table --------------------------------------------------------
cat("\nPrimary MC results (linear drift, 15 rows):\n")
show <- data.frame(
  analyte = primary_results$analyte,
  scenario = primary_results$scenario,
  R_peak_emp = sprintf("%.5f", primary_results$R_peak_empirical),
  R_peak_ana = sprintf("%.5f", primary_results$R_peak_analytical),
  R_mean_emp = sprintf("%.5f", primary_results$R_mean_empirical),
  R_mean_ana = sprintf("%.5f", primary_results$R_mean_analytical),
  U_over_TEa = sprintf("%.4f", primary_results$U_over_TEa),
  blind = ifelse(primary_results$blind_spot_flag, "YES", "no"),
  stringsAsFactors = FALSE
)
print(show, row.names = FALSE)

# ---- blind-spot finding ---------------------------------------------------
flagged <- primary_results[primary_results$blind_spot_flag, , drop = FALSE]
cat(sprintf(
  "\nBlind-spot finding: %d of %d rows satisfy U = 2u_c <= TE_a yet have R_peak > alpha = %.2f.\n",
  nrow(flagged), nrow(primary_results), alpha_target
))
if (nrow(flagged) > 0L) {
  blind_print <- data.frame(
    analyte = flagged$analyte,
    scenario = flagged$scenario,
    U_over_TEa = sprintf("%.4f", flagged$U_over_TEa),
    R_peak = sprintf("%.5f", flagged$R_peak_empirical),
    peak_over_alpha = sprintf("%.2f", flagged$R_peak_empirical / alpha_target),
    stringsAsFactors = FALSE
  )
  print(blind_print, row.names = FALSE)
}
cat(sprintf(
  "\nReference rows (blind spot and high-sigma contrast):\n"
))
for (scenario in c("problematic", "high_sigma")) {
  idx <- which(params$analyte == "Sodium (Na)" & params$scenario == scenario)
  if (length(idx) > 0L) {
    rr <- primary_results[idx[[1L]], , drop = FALSE]
    cat(sprintf(
      "  Sodium %-11s: U/TE_a = %.4f; R_peak(emp) = %.6g; R_peak(analytic) = %.6g; blind_spot = %s\n",
      scenario, rr$U_over_TEa, rr$R_peak_empirical,
      rr$R_peak_analytical, ifelse(rr$blind_spot_flag, "TRUE", "FALSE")
    ))
  }
}

# ---- verification summary -------------------------------------------------
cat("\nVerification against analytical formulas (primary linear run):\n")
cat(sprintf(
  "  Var_t[D]      : max relative error %.3f%%\n",
  100 * .max_or_na(ver_primary$varD_rel_err)
))
cat(sprintf(
  "  Mean drift    : max relative error %.3f%%; max absolute error %.3g%%\n",
  100 * .max_or_na(ver_primary$meanD_rel_err), .max_or_na(ver_primary$meanD_abs_err)
))
cat(sprintf(
  "  Peak risk     : max absolute error %.6g; max relative error %.3f%% (among analytic R_peak >= %.2f)\n",
  .max_or_na(ver_primary$peak_abs_err),
  100 * .max_or_na(ver_primary$peak_rel_err), peak_rel_floor
))
cat(sprintf(
  "  Cycle-mean risk: max absolute error %.6g; max relative error %.3f%% (among analytic R_mean >= %.2f)\n",
  .max_or_na(ver_primary$mean_abs_err),
  100 * .max_or_na(ver_primary$mean_rel_err), mean_rel_floor
))
cat(sprintf(
  "  sigma_rep     : max relative error %.3f%%; sigma_lot: max relative error %.3f%%\n",
  100 * .max_or_na(ver_primary$sigma_rep_rel_err),
  100 * .max_or_na(ver_primary$sigma_lot_rel_err)
))
cat(sprintf(
  "  u_Rw          : max relative error %.3f%%; u_c: max relative error %.3f%%\n",
  100 * .max_or_na(ver_primary$u_Rw_rel_err),
  100 * .max_or_na(ver_primary$u_c_rel_err)
))

if (!is.null(mode_results)) {
  cat(sprintf(
    "\nNon-linear mode checks (Sodium problematic; N_years = %.0f, N_pat = %d):\n",
    mode_check_years, as.integer(mode_check_pat)
  ))
  show_mode <- data.frame(
    mode = verification_mode$drift_mode,
    VarD_emp = sprintf("%.5f", verification_mode$varD_est),
    VarD_ana = sprintf("%.5f", verification_mode$varD_theory),
    meanD_emp = sprintf("%.5f", verification_mode$meanD_est),
    R_peak_emp = sprintf("%.6f", verification_mode$R_peak_empirical),
    R_peak_ana = sprintf("%.6f", verification_mode$R_peak_analytic),
    R_mean_emp = sprintf("%.6f", verification_mode$R_mean_empirical),
    R_mean_ana = sprintf("%.6f", verification_mode$R_mean_analytic),
    U_over_TEa = sprintf("%.4f", mode_results$U_over_TEa),
    stringsAsFactors = FALSE
  )
  print(show_mode, row.names = FALSE)
  cat(sprintf(
    "  mode-check Var_t[D] max rel err %.3f%%; meanD max abs err %.3g%%\n",
    100 * .max_or_na(verification_mode$varD_rel_err),
    .max_or_na(verification_mode$meanD_abs_err)
  ))
  cat(sprintf(
    "  mode-check peak max rel err %.3f%%; mean max rel err %.3f%%\n",
    100 * .max_or_na(verification_mode$peak_rel_err),
    100 * .max_or_na(verification_mode$mean_rel_err)
  ))
}

# ---- precision assertions -------------------------------------------------
# The primary high-sigma rows have analytic peak risks of order 1e-9 to 1e-6;
# they cannot be resolved with a finite patient sample.  Relative peak/mean
# risk assertions therefore apply to rows with a non-negligible analytic risk
# (floors above), while absolute errors are asserted for every row.
if (isTRUE(assertions_enabled)) {
  .assert_less(.max_or_na(verification$varD_rel_err), 0.05,
               "max Var_t[D] relative error")
  .assert_less(.max_or_na(verification$meanD_rel_err), 0.05,
               "max mean-drift relative error")
  .assert_less(.max_or_na(verification$u_Rw_rel_err), 0.05,
               "max u_Rw relative error")
  .assert_less(.max_or_na(verification$u_c_rel_err), 0.05,
               "max u_c relative error")
  .assert_less(.max_or_na(verification$sigma_rep_rel_err), 0.05,
               "max sigma_rep relative error")
  .assert_less(.max_or_na(verification$sigma_lot_rel_err), 0.07,
               "max sigma_lot relative error")
  .assert_less(.max_or_na(verification$peak_abs_err), 0.01,
               "max peak-risk absolute error")
  .assert_less(.max_or_na(verification$mean_abs_err), 0.003,
               "max cycle-mean-risk absolute error")
  .assert_less(.max_or_na(verification$peak_rel_err), 0.10,
               "max peak-risk relative error")
  .assert_less(.max_or_na(verification$mean_rel_err), 0.08,
               "max cycle-mean-risk relative error")
  .assert_less(.max_or_na(verification$meanD_abs_err), 0.01,
               "max mean-drift absolute error (zero-mean regimes)")
  cat("\nAll precision assertions passed.\n")
} else {
  cat("\nPrecision assertions skipped for this low-year smoke run; increase --years (and mode-check-years) for production checks.\n")
}

# ===========================================================================
# FIGURE: sodium problematic, linear drift
# ===========================================================================
if (is.null(profile_fit)) {
  stop("Internal error: sodium problematic profile was not simulated.",
       call. = FALSE)
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("The ggplot2 package is required to produce fig_drift_risk.png.",
       call. = FALSE)
}

p_na <- params[na_prob_idx, , drop = FALSE]
fit_na <- profile_fit
T_na <- fit_na$T_cal
sigma_tot_na <- fit_na$sigma_tot
analytic_phase <- seq(0, T_na, length.out = 401)
analytic_risk <- .risk_normal(
  fit_na$beta * analytic_phase, sigma_tot_na, fit_na$TE_a
)
profile <- fit_na$profile
if (is.null(profile)) stop("Profile data missing.", call. = FALSE)
write.csv(
  data.frame(phase = profile$phase, risk = profile$risk),
  file.path(out_dir, "mc_sodium_profile.csv"),
  row.names = FALSE
)

risk_analytic_df <- data.frame(
  panel = "A. Risk P(|E| > TE_a)",
  phase = analytic_phase,
  value = analytic_risk,
  stringsAsFactors = FALSE
)
mc_daily_df <- data.frame(
  panel = "A. Risk P(|E| > TE_a)",
  phase = profile$phase,
  value = profile$risk,
  stringsAsFactors = FALSE
)
mc_peak_df <- data.frame(
  panel = "A. Risk P(|E| > TE_a)",
  phase = T_na,
  value = fit_na$R_peak_empirical,
  stringsAsFactors = FALSE
)
drift_phase <- seq(0, T_na, length.out = 401)
drift_df <- data.frame(
  panel = "B. Drift D(s), % (vs +/-TE_a)",
  phase = drift_phase,
  value = fit_na$beta * drift_phase,
  stringsAsFactors = FALSE
)

hline_df <- data.frame(
  panel = factor(
    c("A. Risk P(|E| > TE_a)", "B. Drift D(s), % (vs +/-TE_a)", "B. Drift D(s), % (vs +/-TE_a)"),
    levels = c("A. Risk P(|E| > TE_a)", "B. Drift D(s), % (vs +/-TE_a)")
  ),
  y = c(alpha_target, fit_na$TE_a, -fit_na$TE_a),
  stringsAsFactors = FALSE
)
line_label_df <- data.frame(
  panel = factor(
    c("A. Risk P(|E| > TE_a)", "B. Drift D(s), % (vs +/-TE_a)", "B. Drift D(s), % (vs +/-TE_a)"),
    levels = c("A. Risk P(|E| > TE_a)", "B. Drift D(s), % (vs +/-TE_a)")
  ),
  x = c(1.5, 1.5, 1.5),
  y = c(alpha_target, fit_na$TE_a, -fit_na$TE_a),
  label = c(
    sprintf("alpha_crit = %.2f", alpha_target),
    sprintf("TE_a = %.2f%%", fit_na$TE_a),
    sprintf("-TE_a = -%.2f%%", fit_na$TE_a)
  ),
  vjust = c(-0.4, 1.4, -0.4),
  stringsAsFactors = FALSE
)

plot_obj <- ggplot2::ggplot() +
  ggplot2::geom_line(
    data = risk_analytic_df,
    ggplot2::aes(x = phase, y = value, colour = "Analytical R(t | beta t)"),
    linewidth = 1.0
  ) +
  ggplot2::geom_point(
    data = mc_daily_df,
    ggplot2::aes(x = phase, y = value, shape = "MC daily mean"),
    colour = "#c0392b", size = 1.8, alpha = 0.9
  ) +
  ggplot2::geom_point(
    data = mc_peak_df,
    ggplot2::aes(x = phase, y = value, shape = "MC end-of-cycle"),
    colour = "#7b241c", size = 3.2
  ) +
  ggplot2::geom_line(
    data = drift_df,
    ggplot2::aes(x = phase, y = value),
    colour = "#5b2c6f", linewidth = 0.9,
    inherit.aes = FALSE
  ) +
  ggplot2::geom_segment(
    data = hline_df,
    ggplot2::aes(x = 0, xend = max(T_na), y = y, yend = y),
    inherit.aes = FALSE, linetype = "dashed", linewidth = 0.45,
    colour = "#7f8c8d"
  ) +
  ggplot2::geom_text(
    data = line_label_df,
    ggplot2::aes(x = x, y = y, label = label, vjust = vjust),
    inherit.aes = FALSE, size = 3.1, colour = "#566573",
    hjust = 0
  ) +
  ggplot2::facet_wrap(
    ~ panel, ncol = 1, scales = "free_y"
  ) +
  ggplot2::scale_colour_manual(
    values = c("Analytical R(t | beta t)" = "#1f618d"), name = NULL
  ) +
  ggplot2::scale_shape_manual(
    values = c("MC daily mean" = 16, "MC end-of-cycle" = 18), name = NULL
  ) +
  ggplot2::labs(
    title = "Sodium (Na), problematic scenario: patient risk before recalibration",
    subtitle = sprintf(
      "Linear drift beta = %.4f %%/day, T_cal = %d days, TE_a = %.2f%%, alpha_crit = %.2f\nMC: %.0f virtual years, %d patient replicates per day",
      fit_na$beta, T_na, fit_na$TE_a, alpha_target,
      fit_na$N_years, fit_na$N_pat
    ),
    x = "Day within calibration cycle (phase s, days)",
    y = NULL,
    caption = paste(
      "Upper panel: analytical linear-drift R(t | beta*t) and Monte Carlo daily mean risk.",
      "Lower panel: deterministic drift D(s) = beta*s with horizontal +/-TE_a lines.",
      "The MC end-of-cycle point is the simulated just-before-recalibration boundary (s = T_cal).",
      sep = "\n"
    )
  ) +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    legend.position = "bottom",
    strip.text = ggplot2::element_text(face = "bold"),
    plot.caption = ggplot2::element_text(hjust = 0),
    panel.grid.minor = ggplot2::element_blank()
  )

fig_file <- file.path(out_dir, "fig_drift_risk.png")
ggplot2::ggsave(
  filename = fig_file, plot = plot_obj, width = 10, height = 7.2,
  dpi = 300, bg = "white"
)
if (!file.exists(fig_file)) {
  stop("Failed to create fig_drift_risk.png.", call. = FALSE)
}

# ===========================================================================
# WRITE CSV FILES
# ===========================================================================
mc_file <- file.path(out_dir, "mc_results.csv")
write.csv(
  primary_results, mc_file, row.names = FALSE, fileEncoding = "UTF-8",
  na = ""
)

mode_file <- file.path(out_dir, "mc_mode_checks.csv")
if (!is.null(mode_results)) {
  write.csv(
    mode_results, mode_file, row.names = FALSE, fileEncoding = "UTF-8",
    na = ""
  )
}

verification_file <- file.path(out_dir, "mc_verification.csv")
write.csv(
  verification, verification_file, row.names = FALSE,
  fileEncoding = "UTF-8", na = ""
)

# ===========================================================================
# FINAL CONSOLE REPORT
# ===========================================================================
cat("\nFiles written:\n")
cat(sprintf("  %s\n", mc_file))
if (!is.null(mode_results)) cat(sprintf("  %s\n", mode_file))
cat(sprintf("  %s\n", verification_file))
cat(sprintf("  %s\n", fig_file))
cat(sprintf(
  "\nElapsed: %.1f s.  Seed: %d.  Primary years: %.0f; patients/day: %d.\n",
  proc.time()[["elapsed"]] - t_start, as.integer(seed), N_years,
  as.integer(N_pat)
))
cat("Blind-spot criterion: U = 2*u_c_est <= TE_a AND R_peak_empirical > 0.05.\n")
cat("Top-down u_c uses long-run phase moments, the long-run equivalent of a 6-month ISO/TS 20914 assessment.\n")
cat("Note: TE_a is in % and is therefore drawn on the lower error-panel of the figure; alpha_crit is drawn on the risk panel.\n")
