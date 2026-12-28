#!/usr/bin/env Rscript
# ============================================================================
# calc_mu_budget.R
#
# Risk-oriented coupling of measurement uncertainty (ISO/TS 20914) and the
# allowable total error TE_a under calibration drift.
#
# The script provides ONE practical calculator, calc_mu_budget(), which:
#   * builds the uncertainty budget (u_cal, sigma_rep, sigma_lot, drift,
#     sigma_rep + sigma_lot + drift = u_Rw, u_bias, u_c, U = 2 u_c, MAu);
#   * computes the risk-equivalent coupling multiplier gamma(kappa, alpha) by
#     solving max_t R(t) = alpha for u_c in the least-favourable pure-drift
#     envelope (math_framework.md, equation 40);
#   * computes the optimal recalibration interval T_cal* with uniroot();
#   * returns a short Russian recommendation.
#
# Units: all analytical components are in percentage points (%); drift_beta is
# in %/day for drift_mode = "linear" and is converted to an equivalent
# diffusion coefficient or jump amplitude for the other two modes when the
# corresponding process parameters are not supplied explicitly. T_cal is in
# days. All inputs are treated as absolute-target values.
#
# For the diffusion and jump modes the CSV has no sigma_W / lambda_j /
# sigma_jump columns.  The default mapping holds the PHASE-AVERAGED drift
# variance fixed at the linear value beta^2 T^2 / 12:
#
#   diffusion: D(s) = sigma_W W(s),  sigma_W = beta * sqrt(T / 6)
#              -> Var_t[D] = sigma_W^2 T / 2 = beta^2 T^2 / 12
#   jump:      lambda_j = 12/365 per day, sigma_jump = beta*sqrt(T/(6 lambda_j))
#              -> Var_t[D] = lambda_j sigma_jump^2 T / 2 = beta^2 T^2 / 12
#
# Under this explicit convention the three regimes have the same kappa for a
# row, which makes their peak-risk behaviour comparable.  Users who have
# measured process parameters can override sigma_W, lambda_jump and sigma_jump.
# The deterministic linear drift is present only in drift_mode = "linear".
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

.validate_probability <- function(x, name) {
  if (!.is_scalar_number(x) || x <= 0 || x >= 1) {
    stop(sprintf("'%s' must be a finite scalar strictly between 0 and 1.", name),
         call. = FALSE)
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Conditional / marginal instantaneous risk
#
# R(mean = Delta, sd = s) =
#   1 - Phi((TE_a - Delta) / s) + Phi((-TE_a - Delta) / s).
#
# The upper-tail form is used for the first term.  If s == 0 the expression
# is interpreted deterministically (the model never uses s == 0 in the
# continuous calculations, but the guard makes edge cases safe).
# ---------------------------------------------------------------------------
.risk_normal <- function(mean, sd, TEa) {
  if (length(sd) == 1L && isTRUE(sd == 0)) {
    return(as.numeric(abs(mean) > TEa))
  }
  pnorm((TEa - mean) / sd, lower.tail = FALSE) +
    pnorm((-TEa - mean) / sd)
}

# Resolve the drift process for one budget call.  sigma_W, lambda_jump and
# sigma_jump may be NULL, in which case the documented variance-matched mapping
# is used.  The returned parameters are fixed for the whole T_cal* search.
.resolve_drift <- function(drift_beta, T_cal, drift_mode,
                           lambda_jump = NULL, sigma_W = NULL,
                           sigma_jump = NULL) {
  if (!is.character(drift_mode) || length(drift_mode) != 1L ||
      !(drift_mode %in% c("linear", "diffusion", "jump"))) {
    stop("drift_mode must be one of 'linear', 'diffusion', 'jump'.",
         call. = FALSE)
  }
  if (!.is_scalar_number(drift_beta) || drift_beta < 0) {
    stop("drift_beta must be a finite non-negative scalar.", call. = FALSE)
  }
  if (!.is_scalar_number(T_cal) || T_cal <= 0) {
    stop("T_cal must be a positive finite scalar.", call. = FALSE)
  }

  if (drift_mode == "linear") {
    return(list(
      drift_mode = "linear",
      beta_lin = drift_beta,
      sigma_W = 0,
      lambda_jump = 0,
      sigma_jump = 0,
      v_D = drift_beta^2 * T_cal^2 / 12,
      mean_D = drift_beta * T_cal / 2
    ))
  }

  if (drift_mode == "diffusion") {
    if (is.null(sigma_W)) {
      sigma_W <- drift_beta * sqrt(T_cal / 6)
    }
    if (!.is_scalar_number(sigma_W) || sigma_W < 0) {
      stop("sigma_W must be a finite non-negative scalar.", call. = FALSE)
    }
    return(list(
      drift_mode = "diffusion",
      beta_lin = 0,
      sigma_W = sigma_W,
      lambda_jump = 0,
      sigma_jump = 0,
      v_D = sigma_W^2 * T_cal / 2,
      mean_D = 0
    ))
  }

  # Compound-Poisson jump regime.
  if (is.null(lambda_jump)) lambda_jump <- 12 / 365
  if (!.is_scalar_number(lambda_jump) || lambda_jump < 0) {
    stop("lambda_jump must be a finite non-negative scalar.", call. = FALSE)
  }
  if (is.null(sigma_jump)) {
    if (lambda_jump > 0) {
      sigma_jump <- drift_beta * sqrt(T_cal / (6 * lambda_jump))
    } else {
      sigma_jump <- 0
    }
  }
  if (!.is_scalar_number(sigma_jump) || sigma_jump < 0) {
    stop("sigma_jump must be a finite non-negative scalar.", call. = FALSE)
  }
  list(
    drift_mode = "jump",
    beta_lin = 0,
    sigma_W = 0,
    lambda_jump = lambda_jump,
    sigma_jump = sigma_jump,
    v_D = lambda_jump * sigma_jump^2 * T_cal / 2,
    mean_D = 0
  )
}

# Maximum relevant jump count for a Poisson random variable with mean mu.
.jump_nmax <- function(mu) {
  if (!is.finite(mu) || mu <= 0) return(0L)
  q <- stats::qpois(1 - 1e-12, mu)
  if (!is.finite(q)) q <- ceiling(mu + 12 * sqrt(mu) + 20)
  as.integer(max(10L, min(100000L, ceiling(q) + 20L)))
}

# Risk at the end of a cycle of length T evaluated for a drift process whose
# parameters are fixed by .resolve_drift() at the current calibration interval.
# This is the "max_t R(t)" object for the monotone-in-T regimes:
#   linear    : R(T | mean = beta*T, variance = sigma_rep^2+sigma_lot^2+u_cal^2)
#   diffusion : end-of-cycle normal variance sigma_W^2*T
#   jump      : Poisson mixture of normals at time T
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

# Phase-average (cycle-mean) risk; integral over [0, T_cal] of the
# phase-conditional risk.  Linear uses the same integrand as risk_analytical.R.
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

# Risk-equivalent coupling multiplier gamma(kappa, alpha).
#
# Least-favourable pure-drift envelope (math_framework.md equations 37-40):
#   allocate all structured variance to linear drift, u_cal = u_bias = 0,
#   u_c = u_Rw, sigma_rep^2 = (1-kappa) u_c^2, B_max^2 = 12 kappa u_c^2.
# At the end of the cycle:
#   R = 1 - Phi((TE_a - B_max)/(sqrt(1-kappa) u_c))
#       + Phi((-TE_a - B_max)/(sqrt(1-kappa) u_c)).
# For TE_a = 1, solve R = alpha_target for u_c, then gamma = 1 / u_c.  The
# solution is scale-free, so the reference TE_a = 1 is arbitrary.
# ---------------------------------------------------------------------------
.gamma_risk_equivalent <- function(kappa, alpha_target = 0.05,
                                   TE_ref = 1, tol = 1e-12) {
  if (!.is_scalar_number(kappa) || kappa < 0 || kappa >= 1) {
    stop("kappa must be a finite scalar in [0, 1).", call. = FALSE)
  }
  .validate_probability(alpha_target, "alpha_target")
  if (!.is_scalar_number(TE_ref) || TE_ref <= 0) {
    stop("TE_ref must be positive.", call. = FALSE)
  }
  B_coef <- sqrt(12 * kappa)
  S_coef <- sqrt(1 - kappa)

  # log scale keeps the very small u_c end well conditioned.
  f_log_u <- function(log_u) {
    u <- exp(log_u)
    .risk_normal(B_coef * u, S_coef * u, TE_ref) - alpha_target
  }
  lo <- log(1e-12)
  hi <- log(TE_ref)
  f_lo <- f_log_u(lo)
  f_hi <- f_log_u(hi)

  # General safety net for unusual alpha values.
  if (f_lo > 0) {
    while (f_lo > 0 && lo > log(1e-100)) {
      lo <- lo - log(10)
      f_lo <- f_log_u(lo)
    }
  }
  if (f_hi < 0) {
    while (f_hi < 0 && hi < log(TE_ref * 1e6)) {
      hi <- hi + log(2)
      f_hi <- f_log_u(hi)
    }
  }
  if (f_lo > 0 || f_hi < 0) {
    stop("Could not bracket the gamma root; check alpha_target and kappa.",
         call. = FALSE)
  }

  root <- uniroot(f_log_u, interval = c(lo, hi), tol = tol,
                  maxiter = 1000L)$root
  u_star <- exp(root)
  list(gamma = TE_ref / u_star, u_c = u_star)
}

# Large enough positive systematic shift that R(shift) = alpha_target with a
# normal residual standard deviation sigma_tot.  Used as a practical bias
# control threshold in the returned Russian recommendation.
.delta_critical <- function(sigma_tot, TEa, alpha_target) {
  baseline <- .risk_normal(0, sigma_tot, TEa)
  if (baseline >= alpha_target) return(0)
  objective <- function(delta) .risk_normal(delta, sigma_tot, TEa) - alpha_target
  hi <- max(TEa, 1) + 12 * sigma_tot + 1
  while (objective(hi) < 0 && hi < 1e8) hi <- hi * 2
  uniroot(objective, c(0, hi), tol = 1e-11, maxiter = 1000L)$root
}

# Optimal recalibration interval T_cal*: the largest T for which the maximum
# phase-conditional risk on [0, T] does not exceed alpha_target.  In all three
# regimes implemented here that maximum is attained at the end of the cycle,
# so we solve R_peak(T) = alpha_target.  The beta = 0 linear case has a constant
# risk and is handled without calling uniroot.
.find_Tcal_star <- function(drift, sigma_rep, sigma_lot, u_cal, TEa,
                            alpha_target, T_max = 1e7) {
  risk_T <- function(T) {
    .risk_peak_mode(T, drift, sigma_rep, sigma_lot, u_cal, TEa)
  }
  baseline <- risk_T(0)
  if (baseline >= alpha_target) return(0)

  # A constant-risk process: no finite T* is needed to satisfy the target.
  is_constant <-
    (drift$drift_mode == "linear" && drift$beta_lin == 0) ||
    (drift$drift_mode == "diffusion" && drift$sigma_W == 0) ||
    (drift$drift_mode == "jump" &&
       (drift$lambda_jump == 0 || drift$sigma_jump == 0))
  if (is_constant) return(Inf)

  objective <- function(T) risk_T(T) - alpha_target
  hi <- 1
  while (objective(hi) <= 0 && hi < T_max) hi <- hi * 2
  if (objective(hi) <= 0) return(Inf)
  uniroot(objective, c(0, hi), tol = 1e-10, maxiter = 1000L)$root
}

# ---------------------------------------------------------------------------
# Public calculator
# ---------------------------------------------------------------------------
calc_mu_budget <- function(u_cal, sigma_rep, sigma_lot, TE_a, drift_beta,
                           T_cal = 30, alpha_target = 0.05,
                           drift_mode = "linear",
                           lambda_jump = NULL, sigma_W = NULL,
                           sigma_jump = NULL,
                           coverage_factor = 2) {
  nums <- list(u_cal = u_cal, sigma_rep = sigma_rep,
               sigma_lot = sigma_lot, TE_a = TE_a, drift_beta = drift_beta,
               T_cal = T_cal, alpha_target = alpha_target,
               coverage_factor = coverage_factor)
  for (nm in names(nums)) {
    if (!.is_scalar_number(nums[[nm]])) {
      stop(sprintf("'%s' must be a finite numeric scalar.", nm), call. = FALSE)
    }
  }
  if (u_cal < 0) stop("u_cal must be non-negative.", call. = FALSE)
  if (sigma_rep <= 0) stop("sigma_rep must be positive.", call. = FALSE)
  if (sigma_lot < 0) stop("sigma_lot must be non-negative.", call. = FALSE)
  if (TE_a <= 0) stop("TE_a must be positive.", call. = FALSE)
  if (T_cal <= 0) stop("T_cal must be positive.", call. = FALSE)
  if (drift_beta < 0) stop("drift_beta must be non-negative.", call. = FALSE)
  if (coverage_factor <= 0) stop("coverage_factor must be positive.", call. = FALSE)
  .validate_probability(alpha_target, "alpha_target")

  drift <- .resolve_drift(
    drift_beta = drift_beta, T_cal = T_cal, drift_mode = drift_mode,
    lambda_jump = lambda_jump, sigma_W = sigma_W, sigma_jump = sigma_jump
  )

  u_Rw <- sqrt(sigma_rep^2 + sigma_lot^2 + drift$v_D)
  u_bias <- drift$mean_D
  u_c <- sqrt(u_cal^2 + u_Rw^2 + u_bias^2)
  kappa <- (sigma_lot^2 + drift$v_D) / u_Rw^2
  if (!is.finite(kappa) || kappa < 0 || kappa >= 1) {
    stop("The implied kappa is outside [0, 1); sigma_rep is too small for the structural variance.",
         call. = FALSE)
  }

  gamma_fit <- .gamma_risk_equivalent(kappa, alpha_target)
  gamma <- gamma_fit$gamma
  u_c_risk_limit <- TE_a / gamma
  MAu <- TE_a / coverage_factor
  MAu_risk <- u_c_risk_limit

  sigma_tot <- sqrt(sigma_rep^2 + sigma_lot^2 + u_cal^2)
  T_star <- .find_Tcal_star(
    drift = drift, sigma_rep = sigma_rep, sigma_lot = sigma_lot,
    u_cal = u_cal, TEa = TE_a, alpha_target = alpha_target
  )
  risk_peak_current <- .risk_peak_mode(
    T_eval = T_cal, drift = drift, sigma_rep = sigma_rep,
    sigma_lot = sigma_lot, u_cal = u_cal, TEa = TE_a
  )
  risk_mean_current <- .risk_mean_mode(
    T_cal = T_cal, drift = drift, sigma_rep = sigma_rep,
    sigma_lot = sigma_lot, u_cal = u_cal, TEa = TE_a
  )
  if (is.finite(T_star)) {
    risk_peak_Tstar <- .risk_peak_mode(
      T_eval = T_star, drift = drift, sigma_rep = sigma_rep,
      sigma_lot = sigma_lot, u_cal = u_cal, TEa = TE_a
    )
  } else {
    risk_peak_Tstar <- .risk_peak_mode(
      T_eval = T_cal, drift = drift, sigma_rep = sigma_rep,
      sigma_lot = sigma_lot, u_cal = u_cal, TEa = TE_a
    )
  }
  bias_threshold <- .delta_critical(sigma_tot, TE_a, alpha_target)

  # ---- Uncertainty budget ------------------------------------------------
  var_uc <- u_c^2
  v_u_cal <- u_cal^2
  v_rep <- sigma_rep^2
  v_lot <- sigma_lot^2
  v_drift <- drift$v_D
  v_bias <- u_bias^2
  v_Rw <- u_Rw^2

  budget <- data.frame(
    component = c(
      "u_cal", "sigma_rep", "sigma_lot", "drift (Var_t[D])",
      "u_bias", "u_Rw", "u_c", "U (expanded, k=2)", "MAu", "MAu_risk"
    ),
    kind = c(
      "source", "source", "source", "source", "source",
      "subtotal", "total", "expanded", "limit", "limit"
    ),
    value = c(
      u_cal, sigma_rep, sigma_lot, sqrt(v_drift), abs(u_bias), u_Rw, u_c,
      2 * u_c, MAu, MAu_risk
    ),
    variance_contribution = c(
      v_u_cal, v_rep, v_lot, v_drift, v_bias, v_Rw, var_uc, NA, NA, NA
    ),
    percent_of_uc2 = c(
      100 * v_u_cal / var_uc, 100 * v_rep / var_uc,
      100 * v_lot / var_uc, 100 * v_drift / var_uc,
      100 * v_bias / var_uc, 100 * v_Rw / var_uc,
      100, NA, NA, NA
    ),
    note = c(
      "calibrator assigned-value uncertainty",
      "within-run repeatability",
      "between-lot shift (marginal variance; rate does not enter)",
      sprintf("u_drift = sqrt(Var_t[D]); Var_t[D] = %s",
              switch(
                drift$drift_mode,
                linear = sprintf("beta^2*T_cal^2/12 = %.6g", v_drift),
                diffusion = sprintf("sigma_W^2*T_cal/2 = %.6g", v_drift),
                jump = sprintf("lambda_jump*sigma_jump^2*T_cal/2 = %.6g",
                               v_drift)
              )),
      "mean drift = beta*T_cal/2 for linear; 0 for zero-mean diffusion/jump",
      "subtotal sqrt(sigma_rep^2 + sigma_lot^2 + Var_t[D])",
      "sqrt(u_cal^2 + u_Rw^2 + u_bias^2)",
      "U = 2*u_c; conventional 95% expanded uncertainty",
      sprintf("MAu = TE_a / k with k = %.3g", coverage_factor),
      "MAu_risk = TE_a / gamma(kappa, alpha_target); risk-equivalent limit"
    ),
    stringsAsFactors = FALSE
  )

  # ---- Short Russian recommendation, valid UTF-8 --------------------------
  baseline_risk <- .risk_normal(0, sigma_tot, TE_a)
  if (is.infinite(T_star)) {
    recommendation <- sprintf(
      "Перекалибровка по риску не требуется: стационарный риск %.2f%% не превышает целевые %.1f%%; контрольный порог смещения %.2f%%.",
      100 * baseline_risk, 100 * alpha_target, bias_threshold
    )
  } else if (T_star == 0) {
    recommendation <- sprintf(
      "Немедленная перекалибровка: риск уже при T=0 равен %.2f%% (цель %.1f%%); контрольный порог смещения %.2f%%.",
      100 * baseline_risk, 100 * alpha_target, bias_threshold
    )
  } else {
    recommendation <- sprintf(
      "Перекалибровывать каждые %.0f дн.; контрольный порог смещения %.2f%%.",
      T_star, bias_threshold
    )
  }

  list(
    budget = budget,
    kappa = kappa,
    gamma = gamma,
    T_cal_star = T_star,
    recommendation = recommendation,
    u_Rw = u_Rw,
    u_bias = u_bias,
    u_c = u_c,
    U = 2 * u_c,
    MAu = MAu,
    MAu_risk = MAu_risk,
    u_c_risk_limit = u_c_risk_limit,
    bias_threshold = bias_threshold,
    risk_peak_current = risk_peak_current,
    risk_mean_current = risk_mean_current,
    risk_peak_at_Tstar = risk_peak_Tstar,
    drift_mode = drift$drift_mode,
    drift = drift,
    alpha_target = alpha_target,
    coverage_factor = coverage_factor,
    sigma_tot = sigma_tot,
    inputs = list(
      u_cal = u_cal, sigma_rep = sigma_rep, sigma_lot = sigma_lot,
      TE_a = TE_a, drift_beta = drift_beta, T_cal = T_cal
    )
  )
}

# Convenience table of gamma versus kappa.  Two alpha values are returned:
# alpha_target (default 0.05) and the conventional U = 2 u_c level 0.0455.
gamma_kappa_table <- function(alpha_target = 0.05,
                              kappa_grid = seq(0, 0.9, by = 0.1)) {
  .validate_probability(alpha_target, "alpha_target")
  out <- lapply(kappa_grid, function(kappa) {
    g <- .gamma_risk_equivalent(kappa, alpha_target)
    g2 <- .gamma_risk_equivalent(kappa, 0.0455)
    data.frame(
      kappa = kappa,
      gamma = g$gamma,
      u_c_over_TEa = g$u_c,
      gamma_at_alpha_0.0455 = g2$gamma,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

# ===========================================================================
# DEMONSTRATION: run all 15 rows of params_analytes.csv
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

alpha_target <- 0.05
gamma_table <- gamma_kappa_table(alpha_target = alpha_target)
gamma_zero <- gamma_table$gamma[gamma_table$kappa == 0]
gamma_zero_0455 <- gamma_table$gamma_at_alpha_0.0455[
  gamma_table$kappa == 0
]
classic_5pct <- qnorm(1 - alpha_target / 2)
if (abs(gamma_zero - classic_5pct) > 1e-4) {
  stop(sprintf(
    "Gamma(0, %.4f) = %.8f does not match the exact normal multiplier %.8f.",
    alpha_target, gamma_zero, classic_5pct
  ), call. = FALSE)
}
if (abs(gamma_zero_0455 - 2) > 1e-3) {
  stop(sprintf(
    "Gamma(0, 0.0455) = %.8f does not recover the conventional k = 2.",
    gamma_zero_0455
  ), call. = FALSE)
}

results <- lapply(seq_len(nrow(params)), function(i) {
  p <- params[i, ]
  fit <- calc_mu_budget(
    u_cal = p$u_cal, sigma_rep = p$sigma_rep, sigma_lot = p$sigma_lot,
    TE_a = p$TE_a, drift_beta = p$drift_beta, T_cal = p$T_cal,
    alpha_target = alpha_target, drift_mode = "linear"
  )
  data.frame(
    analyte = p$analyte,
    scenario = p$scenario,
    drift_mode = fit$drift_mode,
    kappa = fit$kappa,
    u_Rw = fit$u_Rw,
    u_bias = fit$u_bias,
    u_c = fit$u_c,
    U_over_TEa = fit$U / p$TE_a,
    MAu = fit$MAu,
    gamma = fit$gamma,
    u_c_risk_limit = fit$u_c_risk_limit,
    T_cal = p$T_cal,
    T_cal_star = fit$T_cal_star,
    bias_threshold_pct = fit$bias_threshold,
    R_peak_current = fit$risk_peak_current,
    R_mean_current = fit$risk_mean_current,
    R_peak_at_Tstar = fit$risk_peak_at_Tstar,
    recommendation = fit$recommendation,
    stringsAsFactors = FALSE
  )
})
results <- do.call(rbind, results)

cat("\n=== Risk-oriented MU / TE_a coupling calculator ===\n")
cat(sprintf(
  "alpha_target = %.3f; conventional k = 2 corresponds to alpha = %.4f\n",
  alpha_target, 2 * (1 - pnorm(2))
))
cat(sprintf(
  "gamma(kappa=0, alpha=%.3f) = %.8f  (exact normal multiplier)\n",
  alpha_target, gamma_zero
))
cat(sprintf(
  "gamma(kappa=0, alpha=0.0455) = %.8f  (U = 2 u_c classic check)\n\n",
  gamma_zero_0455
))

cat("Gamma versus kappa (risk-equivalent pure-drift envelope):\n")
gamma_print <- gamma_table
gamma_print$gamma <- sprintf("%.4f", gamma_print$gamma)
gamma_print$gamma_at_alpha_0.0455 <-
  sprintf("%.4f", gamma_print$gamma_at_alpha_0.0455)
gamma_print$u_c_over_TEa <- sprintf("%.4f", gamma_print$u_c_over_TEa)
print(gamma_print, row.names = FALSE)

cat("\nPer-analyte results (linear drift, full 15-row table):\n")
show <- data.frame(
  analyte = results$analyte,
  scenario = results$scenario,
  kappa = sprintf("%.3f", results$kappa),
  gamma = sprintf("%.3f", results$gamma),
  T_cal = sprintf("%.0f", results$T_cal),
  T_cal_star = ifelse(is.infinite(results$T_cal_star), "Inf",
                      sprintf("%.2f", results$T_cal_star)),
  u_c = sprintf("%.4f", results$u_c),
  U_over_TEa = sprintf("%.4f", results$U_over_TEa),
  R_peak = sprintf("%.4f", results$R_peak_current),
  stringsAsFactors = FALSE
)
print(show, row.names = FALSE)

na_idx <- which(results$analyte == "Sodium (Na)" &
                  results$scenario == "problematic")
if (length(na_idx) > 0L) {
  cat("\nSodium problematic:\n")
  cat(sprintf("  u_Rw = %.4f%%, u_bias = %.4f%%, u_c = %.4f%%, U/TE_a = %.4f\n",
              results$u_Rw[na_idx], results$u_bias[na_idx],
              results$u_c[na_idx], results$U_over_TEa[na_idx]))
  cat(sprintf("  kappa = %.4f, gamma = %.4f, T_cal* = %.2f days\n",
              results$kappa[na_idx], results$gamma[na_idx],
              results$T_cal_star[na_idx]))
  cat(sprintf("  recommendation: %s\n", results$recommendation[na_idx]))
}

cat("\nRecommendations are stored in calc_mu_budget_results.csv for all rows.\n")

out_file <- file.path(out_dir, "calc_mu_budget_results.csv")
write.csv(
  results, out_file, row.names = FALSE, fileEncoding = "UTF-8", na = ""
)
gamma_file <- file.path(out_dir, "gamma_kappa_table.csv")
write.csv(
  gamma_table, gamma_file, row.names = FALSE, fileEncoding = "UTF-8",
  na = ""
)

if (!file.exists(out_file) || !file.exists(gamma_file)) {
  stop("Failed to write calc_mu_budget output files.", call. = FALSE)
}
cat(sprintf("Wrote: %s\n", out_file))
cat(sprintf("Wrote: %s\n", gamma_file))
