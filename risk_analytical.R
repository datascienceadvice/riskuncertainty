#!/usr/bin/env Rscript
# ============================================================================
# risk_analytical.R
#
# Analytical (not Monte Carlo) solver for the risk-oriented coupling of
# measurement uncertainty and allowable total error under linear calibration
# drift.  The model is defined in math_framework.md.
#
# Units
#   TE_a, u_cal, sigma_rep, sigma_lot, MAu : percentage points (%)
#   drift_beta                             : % per day
#   T_cal, T_cal*, Tmax                   : days
#
# Conventions used by the risk functions
#   * Drift is absolute-target linear drift: D(s) = beta * s, s = t mod T_cal.
#     The end-of-cycle (worst) deterministic shift is beta * T_cal.
#   * sigma_rep_tot^2 = sigma_rep^2 + sigma_lot^2 + u_cal^2.  The three terms
#     are independent zero-mean normal components; the drift mean beta*t is
#     not added to this variance.
#   * lambda_lot is retained in the signatures because it drives the lot
#     process in time.  It does not appear in the marginal linear-drift
#     variance: at a fixed time L_k(t) has variance sigma_lot^2, independent of
#     the lot-change intensity.  It enters the Monte Carlo path simulation.
#   * Only drift_mode = "linear" is implemented here.  Diffusion and jump
#     drift are treated analytically in math_framework.md and are left for the
#     Monte Carlo cross-check.
# ============================================================================

# ---------------------------------------------------------------------------
# Helper: directory containing this script (so params_analytes.csv can be read
# regardless of the caller's working directory).
# ---------------------------------------------------------------------------
.script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    path <- sub("^--file=", "", file_arg[[1L]])
    return(dirname(normalizePath(path, mustWork = FALSE)))
  }
  getwd()
}

# Internal validation for the common model arguments.
.validate_common <- function(sigma_rep, sigma_lot, lambda_lot, u_cal, TEa,
                             drift_mode) {
  if (!identical(drift_mode, "linear")) {
    stop("drift_mode must be 'linear'; this analytical solver implements linear drift only.",
         call. = FALSE)
  }
  nums <- list(sigma_rep = sigma_rep, sigma_lot = sigma_lot,
               lambda_lot = lambda_lot, u_cal = u_cal, TEa = TEa)
  for (nm in names(nums)) {
    x <- nums[[nm]]
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
      stop(sprintf("'%s' must be a finite numeric scalar.", nm), call. = FALSE)
    }
  }
  if (sigma_rep <= 0) stop("sigma_rep must be positive.", call. = FALSE)
  if (sigma_lot < 0) stop("sigma_lot must be non-negative.", call. = FALSE)
  if (u_cal < 0) stop("u_cal must be non-negative.", call. = FALSE)
  if (lambda_lot < 0) stop("lambda_lot must be non-negative.", call. = FALSE)
  if (TEa <= 0) stop("TEa must be positive.", call. = FALSE)
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# 1. Conditional instantaneous patient risk
#
#   R(t | Delta) = P(|Delta + epsilon_t| > TEa | Delta)
#               = 1 - Phi((TEa - Delta)/sigma_rep)
#                 + Phi((-TEa - Delta)/sigma_rep)
#
# The upper-tail form pnorm(..., lower.tail = FALSE) is used instead of
# 1 - pnorm(...) to avoid catastrophic cancellation far in the tail.
# t is part of the signature because risk is indexed by time; conditional on
# Delta, the formula itself does not depend on t.
# ---------------------------------------------------------------------------
risk_instant <- function(t, Delta, TEa, sigma_rep) {
  if (!is.numeric(sigma_rep) || length(sigma_rep) != 1L ||
      !is.finite(sigma_rep) || sigma_rep <= 0) {
    stop("sigma_rep must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(TEa) || length(TEa) != 1L || !is.finite(TEa) || TEa <= 0) {
    stop("TEa must be a positive finite scalar.", call. = FALSE)
  }
  pnorm((TEa - Delta) / sigma_rep, lower.tail = FALSE) +
    pnorm((-TEa - Delta) / sigma_rep)
}

# ---------------------------------------------------------------------------
# 2. Mean risk per calibration cycle
#
# For linear drift and independent zero-mean normal calibration and lot
# effects, at phase t the accumulated systematic shift before epsilon is
#   Delta(t) ~ N(beta*t, u_cal^2 + sigma_lot^2).
# Adding repeatability gives E(t) ~ N(beta*t, sigma_rep_tot^2), where
#   sigma_rep_tot^2 = sigma_rep^2 + u_cal^2 + sigma_lot^2.
# Therefore
#   R_bar = (1/T_cal) * integral_0^T_cal
#             [1 - Phi((TEa - beta*t)/sigma_rep_tot)
#              + Phi((-TEa - beta*t)/sigma_rep_tot)] dt.
# ---------------------------------------------------------------------------
risk_cycle_mean <- function(T_cal, beta, sigma_rep, sigma_lot, lambda_lot,
                            u_cal, TEa, drift_mode = "linear") {
  if (!is.numeric(T_cal) || length(T_cal) != 1L || !is.finite(T_cal) ||
      T_cal <= 0) {
    stop("T_cal must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(beta) || length(beta) != 1L || !is.finite(beta)) {
    stop("beta must be a finite numeric scalar.", call. = FALSE)
  }
  if (beta < 0) {
    stop("beta must be non-negative (enter the drift magnitude); risk is even in the drift direction.",
         call. = FALSE)
  }
  .validate_common(sigma_rep, sigma_lot, lambda_lot, u_cal, TEa, drift_mode)

  sigma_tot <- sqrt(sigma_rep^2 + sigma_lot^2 + u_cal^2)

  integrand <- function(t) {
    pnorm((TEa - beta * t) / sigma_tot, lower.tail = FALSE) +
      pnorm((-TEa - beta * t) / sigma_tot)
  }

  value <- integrate(
    integrand,
    lower = 0,
    upper = T_cal,
    rel.tol = 1e-10,
    abs.tol = 1e-14,
    subdivisions = 200L,
    stop.on.error = TRUE
  )$value

  value / T_cal
}

# ---------------------------------------------------------------------------
# 3. Peak risk immediately before recalibration
#
#   R_peak = R(T_cal | E[Delta(T_cal)] = beta*T_cal)
#          = 1 - Phi((TEa - beta*T_cal)/sigma_rep_tot)
#            + Phi((-TEa - beta*T_cal)/sigma_rep_tot).
#
# The accumulated drift beta*T_cal is used, not the cycle-average beta*T_cal/2.
# T_cal = 0 is allowed for root bracketing; it gives the no-drift baseline.
# ---------------------------------------------------------------------------
risk_peak <- function(T_cal, beta, sigma_rep, sigma_lot, lambda_lot,
                      u_cal, TEa, drift_mode = "linear") {
  if (!is.numeric(T_cal) || length(T_cal) != 1L || !is.finite(T_cal) ||
      T_cal < 0) {
    stop("T_cal must be a non-negative finite scalar.", call. = FALSE)
  }
  if (!is.numeric(beta) || length(beta) != 1L || !is.finite(beta)) {
    stop("beta must be a finite numeric scalar.", call. = FALSE)
  }
  if (beta < 0) {
    stop("beta must be non-negative (enter the drift magnitude); risk is even in the drift direction.",
         call. = FALSE)
  }
  .validate_common(sigma_rep, sigma_lot, lambda_lot, u_cal, TEa, drift_mode)

  sigma_tot <- sqrt(sigma_rep^2 + sigma_lot^2 + u_cal^2)
  risk_instant(T_cal, beta * T_cal, TEa, sigma_tot)
}

# ---------------------------------------------------------------------------
# 4. Optimal calibration interval
#
#   T_cal* = sup{ T > 0 : max_{t in [0, T]} R(t) <= target_alpha }.
#
# For beta > 0 and linear drift, risk is increasing in t, so the cycle maximum
# is R_peak(T).  We solve R_peak(T) = target_alpha with uniroot() over
# [0, Tmax] after explicit endpoint checks.  No-root / unbounded cases return
# NA_real_ with an explanatory message.
# ---------------------------------------------------------------------------
find_Tcal_star <- function(target_alpha, beta, sigma_rep, sigma_lot,
                           lambda_lot, u_cal, TEa, drift_mode = "linear",
                           Tmax = 3650, tol = 1e-10) {
  if (!is.numeric(target_alpha) || length(target_alpha) != 1L ||
      !is.finite(target_alpha) || target_alpha <= 0 || target_alpha >= 1) {
    stop("target_alpha must be a finite scalar strictly between 0 and 1.",
         call. = FALSE)
  }
  if (!is.numeric(Tmax) || length(Tmax) != 1L || !is.finite(Tmax) ||
      Tmax <= 0) {
    stop("Tmax must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(beta) || length(beta) != 1L || !is.finite(beta)) {
    stop("beta must be a finite numeric scalar.", call. = FALSE)
  }
  if (beta < 0) {
    stop("beta must be non-negative (enter the drift magnitude).",
         call. = FALSE)
  }
  .validate_common(sigma_rep, sigma_lot, lambda_lot, u_cal, TEa, drift_mode)

  baseline <- risk_peak(0, beta, sigma_rep, sigma_lot, lambda_lot, u_cal,
                        TEa, drift_mode = drift_mode)

  if (beta == 0) {
    message(sprintf(
      "No finite T_cal*: beta = 0, so risk stays at %.6f. Returning NA.",
      baseline
    ))
    return(NA_real_)
  }

  if (baseline >= target_alpha) {
    message(sprintf(
      "No positive T_cal*: baseline risk %.6f already >= target_alpha %.6f; recalibrate immediately. Returning NA.",
      baseline, target_alpha
    ))
    return(NA_real_)
  }

  objective <- function(T) {
    risk_peak(T, beta, sigma_rep, sigma_lot, lambda_lot, u_cal, TEa,
              drift_mode = drift_mode) - target_alpha
  }

  f0 <- objective(0)
  fmax <- objective(Tmax)

  if (!is.finite(fmax)) {
    message("Risk evaluation at Tmax is not finite; returning NA.")
    return(NA_real_)
  }

  if (f0 >= 0) {
    message("No positive T_cal*: risk at T = 0 already meets or exceeds target. Returning NA.")
    return(NA_real_)
  }

  if (fmax <= 0) {
    message(sprintf(
      "No root within Tmax = %.1f days: peak risk at Tmax is %.6f (target %.6f). Returning NA.",
      Tmax, fmax + target_alpha, target_alpha
    ))
    return(NA_real_)
  }

  fit <- uniroot(
    objective,
    interval = c(0, Tmax),
    tol = tol,
    maxiter = 1000L
  )
  fit$root
}

# ===========================================================================
# DEMONSTRATION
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

params <- read.csv(
  params_path,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8",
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

# target_alpha is the maximum acceptable mean instantaneous patient risk.
# Tmax bounds the numerical search for T_cal*.
alpha_target <- 0.05
Tmax <- 3650

# params_analytes.csv intentionally has no lambda_lot column.  The analytical
# marginal does not depend on it, so the demonstration passes a fixed
# representative rate of 12 lot changes per year.
lambda_lot_demo <- 12 / 365

results <- lapply(seq_len(nrow(params)), function(i) {
  p <- params[i, ]
  data.frame(
    analyte = p$analyte,
    scenario = p$scenario,
    R_bar = risk_cycle_mean(
      T_cal = p$T_cal,
      beta = p$drift_beta,
      sigma_rep = p$sigma_rep,
      sigma_lot = p$sigma_lot,
      lambda_lot = lambda_lot_demo,
      u_cal = p$u_cal,
      TEa = p$TE_a
    ),
    R_peak = risk_peak(
      T_cal = p$T_cal,
      beta = p$drift_beta,
      sigma_rep = p$sigma_rep,
      sigma_lot = p$sigma_lot,
      lambda_lot = lambda_lot_demo,
      u_cal = p$u_cal,
      TEa = p$TE_a
    ),
    T_cal_star = find_Tcal_star(
      target_alpha = alpha_target,
      beta = p$drift_beta,
      sigma_rep = p$sigma_rep,
      sigma_lot = p$sigma_lot,
      lambda_lot = lambda_lot_demo,
      u_cal = p$u_cal,
      TEa = p$TE_a,
      Tmax = Tmax
    ),
    stringsAsFactors = FALSE
  )
})

results <- do.call(rbind, results)

output_table <- data.frame(
  analyte = results$analyte,
  scenario = results$scenario,
  R_bar = sprintf("%.4f", results$R_bar),
  R_peak = sprintf("%.4f", results$R_peak),
  T_cal_star = ifelse(
    is.na(results$T_cal_star),
    "NA",
    sprintf("%.4f", results$T_cal_star)
  ),
  stringsAsFactors = FALSE
)

cat("\nAnalytical risk results for params_analytes.csv\n")
cat(sprintf("alpha_target = %.2f; Tmax = %.0f days; lambda_lot = %.6f per day (12 lots/year)\n\n",
            alpha_target, Tmax, lambda_lot_demo))
print(output_table, row.names = FALSE)

cat("\nR_bar is the risk averaged over the calibration cycle; R_peak is the mean\n")
cat("risk at the end of the cycle with accumulated drift beta*T_cal; T_cal* is\n")
cat("the calibration interval at which the cycle-maximum risk equals alpha_target.\n")
cat("These analytical results will be cross-checked against Monte Carlo in sim_drift_mc.R.\n")
