#!/usr/bin/env Rscript
# ============================================================================
# nhanes_clinical_analytical.R
#
# SEED-FREE (analytical) clinical translation of calibration drift.
#
# Instead of simulating a single calibration cycle with random draws of
# delta_cal, L and epsilon, this script computes the EXACT probability that
# each real NHANES participant crosses a clinical decision threshold at each
# day t of the calibration cycle, by marginalising over the (independent,
# Gaussian) error components analytically.
#
# Error model (identical to nhanes_clinical_impact.R):
#   measured = true * (1 + E(t)/100),   E(t) = delta_cal + L + beta*t + eps
#   delta_cal ~ N(0, u_cal^2),  L ~ N(0, sigma_lot^2),  eps ~ N(0, sigma_rep^2)
#   => relative error E(t) ~ N(beta*t, u_cal^2 + sigma_lot^2 + sigma_rep^2)
#   => measured | true ~ N(true*(1+beta*t/100),
#                            (true*s_rel)^2),  s_rel = sqrt(u_cal^2+sigma_lot^2+sigma_rep^2)/100
#
# HbA1c crossing (true < C, measured >= C):
#   P_i(t) = Phi( (true_i*(1+beta*t/100) - C) / (true_i*s_rel) )
# eGFR crossing (true >= C, measured < C), using monotonicity of eGFR in Scr:
#   find Cr_crit,i s.t. eGFR(Cr_crit,i) = C, then
#   P_i(t) = Phi( (Cr_crit,i - true_i*(1+beta*t/100)) / (true_i*s_rel) )
#
# Outputs:
#   nhanes_clinical_analytical_results.csv
#   fig_clinical_misclassification_analytical.png
# ============================================================================

options(stringsAsFactors = FALSE, timeout = 180)
suppressPackageStartupMessages(library(ggplot2))

.script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]),
                                 mustWork = FALSE)))
  }
  getwd()
}
SCRIPT_DIR <- .script_dir()
OUT_DIR <- SCRIPT_DIR

.cli_value <- function(name, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0L) return(default)
  sub(paste0("^--", name, "="), "", hit[[length(hit)]])
}
SCENARIO <- .cli_value("scenario", "problematic")
FORCE_SYNTHETIC <- any(commandArgs(trailingOnly = TRUE) == "--force-synthetic")
ALPHA_CRIT <- 0.05
ACCEPT_PCT <- 100 * ALPHA_CRIT
FIG_PATH <- file.path(OUT_DIR, "fig_clinical_misclassification_analytical.png")
CSV_PATH <- file.path(OUT_DIR, "nhanes_clinical_analytical_results.csv")

.first_existing <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0L) NA_character_ else hit[[1L]]
}
PARAMS_PATH <- .first_existing(c(
  file.path(SCRIPT_DIR, "params_analytes.csv"),
  file.path(getwd(), "params_analytes.csv")
))
DATA_DIR <- {
  candidates <- unique(c(
    file.path(SCRIPT_DIR, "data", "nhanes_2017_2020"),
    file.path(getwd(), "data", "nhanes_2017_2020")
  ))
  existing <- candidates[dir.exists(candidates)]
  if (length(existing) > 0L) existing[[1L]] else candidates[[1L]]
}

# ---------------------------------------------------------------------------
# Parameters (same defaults / reader as the simulation script)
# ---------------------------------------------------------------------------
.default_params <- function() {
  data.frame(analyte = c("HbA1c", "Creatinine"), u_cal = c(1.5, 1.5),
             sigma_rep = c(1.5, 1.5), sigma_lot = c(1.0, 1.0),
             TE_a = c(3.0, 10.0), drift_beta = c(0.02, 0.02),
             T_cal = c(30, 30), stringsAsFactors = FALSE)
}
.read_parameters <- function(scenario) {
  defaults <- .default_params()
  if (is.na(PARAMS_PATH)) return(list(df = defaults, source = "built-in defaults"))
  raw <- tryCatch(read.csv(PARAMS_PATH, stringsAsFactors = FALSE,
                           fileEncoding = "UTF-8", check.names = FALSE),
                  error = function(e) NULL)
  if (is.null(raw)) return(list(df = defaults, source = "built-in defaults"))
  required <- c("analyte", "u_cal", "sigma_rep", "sigma_lot", "TE_a",
                "drift_beta", "T_cal")
  if (!all(required %in% names(raw))) return(list(df = defaults, source = "built-in defaults"))
  if (!"scenario" %in% names(raw)) raw$scenario <- "default"
  pick <- function(keys) {
    idx <- which(tolower(trimws(raw$analyte)) %in% tolower(keys))
    if (length(idx) == 0L) return(NULL)
    if ("scenario" %in% names(raw)) {
      hit <- idx[tolower(trimws(raw$scenario[idx])) == tolower(trimws(scenario))]
      if (length(hit) > 0L) return(raw[hit[[1L]], , drop = FALSE])
    }
    raw[idx[[1L]], , drop = FALSE]
  }
  keep <- required
  h <- pick(c("hba1c", "hemoglobin a1c", "glycohemoglobin", "glucose"))
  c <- pick(c("creatinine", "serum creatinine"))
  if (is.null(h)) h <- defaults[defaults$analyte == "HbA1c", keep, drop = FALSE] else h <- h[, keep, drop = FALSE]
  if (is.null(c)) c <- defaults[defaults$analyte == "Creatinine", keep, drop = FALSE] else c <- c[, keep, drop = FALSE]
  out <- rbind(h, c)
  for (nm in c("u_cal","sigma_rep","sigma_lot","TE_a","drift_beta","T_cal"))
    out[[nm]] <- as.numeric(out[[nm]])
  list(df = out, source = normalizePath(PARAMS_PATH, mustWork = FALSE))
}
PARAMS <- .read_parameters(SCENARIO)
PARAM_DF <- PARAMS$df

# ---------------------------------------------------------------------------
# CKD-EPI 2021 (race-free)
# ---------------------------------------------------------------------------
ckd_epi_2021 <- function(creatinine, age, female) {
  kappa <- ifelse(female, 0.7, 0.9)
  alpha <- ifelse(female, -0.241, -0.302)
  ratio <- creatinine / kappa
  142 * pmin(ratio, 1)^alpha * pmax(ratio, 1)^(-1.200) *
    0.9938^age * ifelse(female, 1.012, 1)
}

# ---------------------------------------------------------------------------
# Data loading (real NHANES or synthetic fallback)
# ---------------------------------------------------------------------------
.XPT_HEADER <- "HEADER RECORD"
.valid_xpt <- function(path) {
  if (!file.exists(path)) return(FALSE)
  size <- file.info(path)$size
  if (is.na(size) || size < 1000) return(FALSE)
  con <- file(path, "rb"); on.exit(close(con), add = TRUE)
  raw <- readBin(con, what = "raw", n = 60L)
  length(raw) >= 60L && grepl(.XPT_HEADER, rawToChar(raw), fixed = TRUE)
}
.read_xpt <- function(path) {
  if (requireNamespace("foreign", quietly = TRUE)) return(as.data.frame(foreign::read.xport(path)))
  if (requireNamespace("haven", quietly = TRUE)) return(as.data.frame(haven::read_xpt(path)))
  stop("No XPT reader available.")
}
.load_real_nhanes <- function(data_dir) {
  if (!requireNamespace("foreign", quietly = TRUE) &&
      !requireNamespace("haven", quietly = TRUE))
    return(list(ok = FALSE, reason = "no XPT reader"))
  f <- list(P_DEMO.xpt = file.path(data_dir, "P_DEMO.xpt"),
            P_GHB.xpt = file.path(data_dir, "P_GHB.xpt"),
            P_BIOPRO.xpt = file.path(data_dir, "P_BIOPRO.xpt"))
  if (!all(vapply(f, .valid_xpt, logical(1))))
    return(list(ok = FALSE, reason = "cached XPT files missing/invalid"))
  demo <- .read_xpt(f$P_DEMO.xpt); ghb <- .read_xpt(f$P_GHB.xpt); bio <- .read_xpt(f$P_BIOPRO.xpt)
  raw <- merge(demo[, c("SEQN","RIDAGEYR","RIAGENDR")],
               ghb[, c("SEQN","LBXGH")], by = "SEQN", all = FALSE)
  raw <- merge(raw, bio[, c("SEQN","LBXSCR")], by = "SEQN", all = FALSE)
  names(raw) <- c("id","age","sex_code","hba1c","creatinine")
  raw <- raw[!is.na(raw$age) & raw$age >= 20 & raw$sex_code %in% c(1,2) &
               !is.na(raw$hba1c) & !is.na(raw$creatinine), ]
  sex <- ifelse(raw$sex_code == 1, "Male", "Female")
  cohort <- data.frame(id = raw$id, age = as.numeric(raw$age), sex = sex,
                       hba1c = as.numeric(raw$hba1c),
                       creatinine = as.numeric(raw$creatinine),
                       stringsAsFactors = FALSE)
  cohort$egfr <- ckd_epi_2021(cohort$creatinine, cohort$age, cohort$sex == "Female")
  list(ok = TRUE, cohort = cohort)
}
.generate_synthetic <- function(n = 8000) {
  set.seed(20240101L)
  age <- round(runif(n, 20, 80)); female <- runif(n) < 0.5
  sex <- ifelse(female, "Female", "Male")
  hba1c <- rnorm(n, 5.6, 0.6); creatinine <- exp(rnorm(n, -0.02, 0.3))
  cohort <- data.frame(id = seq_len(n), age = age, sex = sex,
                       hba1c = hba1c, creatinine = creatinine)
  cohort$egfr <- ckd_epi_2021(cohort$creatinine, cohort$age, female)
  cohort
}

COHORT_IS_REAL <- FALSE
if (!FORCE_SYNTHETIC) {
  res <- .load_real_nhanes(DATA_DIR)
  if (isTRUE(res$ok)) { COHORT <- res$cohort; COHORT_IS_REAL <- TRUE }
}
if (!COHORT_IS_REAL) {
  COHORT <- .generate_synthetic()
}
DATA_LABEL <- if (COHORT_IS_REAL) "REAL NHANES 2017-March 2020 pre-pandemic" else "SYNTHETIC (NOT NHANES)"
N <- nrow(COHORT)

# ---------------------------------------------------------------------------
# Analytical marginalisation
# ---------------------------------------------------------------------------
# s_rel = sqrt(u_cal^2 + sigma_lot^2 + sigma_rep^2) / 100
.analytical_crossings <- function(cohort, p, kind) {
  n <- nrow(cohort); T_cal <- as.integer(p$T_cal); days <- seq_len(T_cal)
  s_rel <- sqrt(p$u_cal^2 + p$sigma_lot^2 + p$sigma_rep^2) / 100
  beta <- p$drift_beta
  if (kind == "hba1c") {
    x <- cohort$hba1c
    thr <- c(prediabetes = 5.7, diabetes = 6.5)
    out <- list()
    for (nm in names(thr)) {
      C <- thr[[nm]]
      sel <- x < C
      xi <- x[sel]
      # P(measured >= C) = Phi((xi*(1+beta*t/100) - C) / (xi*s_rel))
      mat <- matrix(0, nrow = length(xi), ncol = T_cal)
      for (t in days) {
        mu <- xi * (1 + beta * t / 100)
        mat[, t] <- pnorm((mu - C) / (xi * s_rel))
      }
      pct <- 100 * colSums(mat) / n
      out[[nm]] <- data.frame(analyte = "HbA1c", threshold = C, day = days,
                              pct_misclassified = pct,
                              label = paste0("HbA1c-", nm), stringsAsFactors = FALSE)
    }
    do.call(rbind, out)
  } else if (kind == "creatinine") {
    x <- cohort$creatinine
    true_egfr <- cohort$egfr
    age <- cohort$age; female <- cohort$sex == "Female"
    thr <- c("60" = 60, "90" = 90)
    out <- list()
    for (nm in names(thr)) {
      C <- as.numeric(thr[[nm]])
      sel <- true_egfr >= C
      xi <- x[sel]; agei <- age[sel]; femalei <- female[sel]
      # find Cr_crit s.t. eGFR(Cr_crit) = C, via uniroot per patient
      Cr_crit <- vapply(seq_along(xi), function(j) {
        g <- function(scr) ckd_epi_2021(scr, agei[j], femalei[j]) - C
        lo <- 0.05; hi <- 20
        # widen hi until sign change (g decreasing in scr)
        while (g(hi) > 0) hi <- hi * 2
        uniroot(g, c(lo, hi), tol = 1e-8)$root
      }, numeric(1))
      # crossing: measured creatinine > Cr_crit  =>  measured eGFR < C
      # P(measured > Cr_crit) = Phi((mu - Cr_crit) / (xi*s_rel)), mu = xi*(1+beta*t/100)
      mat <- matrix(0, nrow = length(xi), ncol = T_cal)
      for (t in days) {
        mu <- xi * (1 + beta * t / 100)
        mat[, t] <- pnorm((mu - Cr_crit) / (xi * s_rel))
      }
      pct <- 100 * colSums(mat) / n
      out[[nm]] <- data.frame(analyte = "eGFR", threshold = C, day = days,
                              pct_misclassified = pct,
                              label = paste0("eGFR-", nm), stringsAsFactors = FALSE)
    }
    do.call(rbind, out)
  } else stop("unknown kind")
}

hba1c_p <- PARAM_DF[PARAM_DF$analyte == "HbA1c", , drop = FALSE]
creat_p <- PARAM_DF[PARAM_DF$analyte == "Creatinine", , drop = FALSE]
hba1c_res <- .analytical_crossings(COHORT, hba1c_p, "hba1c")
creat_res <- .analytical_crossings(COHORT, creat_p, "creatinine")
RESULTS <- rbind(hba1c_res, creat_res)

CSV_RESULTS <- RESULTS[, c("analyte","threshold","day","pct_misclassified")]
write.csv(CSV_RESULTS, CSV_PATH, row.names = FALSE, quote = FALSE,
          fileEncoding = "UTF-8")

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
LABEL_LEVELS <- c("HbA1c-prediabetes","HbA1c-diabetes","eGFR-60","eGFR-90")
summ <- lapply(LABEL_LEVELS, function(lab) {
  d <- RESULTS[RESULTS$label == lab, , drop = FALSE]
  above <- which(d$pct_misclassified > ACCEPT_PCT)
  data.frame(threshold = lab,
             max_pct = round(max(d$pct_misclassified), 3),
             day_of_max = d$day[which.max(d$pct_misclassified)],
             first_day_above_5pct = if (length(above) > 0L) above[[1L]] else NA)
})
SUMMARY <- do.call(rbind, summ)

cat("\n", strrep("=", 78), "\n", sep = "")
cat("NHANES CLINICAL IMPACT — ANALYTICAL (SEED-FREE) CALCULATION\n")
cat(strrep("=", 78), "\n", sep = "")
cat(sprintf("DATA SOURCE : %s (N = %s)\n", DATA_LABEL, format(N, big.mark = ",")))
cat(sprintf("SCENARIO    : %s\n", SCENARIO))
cat("METHOD      : exact marginalisation over delta_cal, L and eps (no Monte Carlo)\n")
cat("\nCLINICAL MISCLASSIFICATION SUMMARY (analytical, % of all N patients)\n")
cat(sprintf("  Clinical acceptability threshold: %.2f%%\n", ACCEPT_PCT))
print(SUMMARY, row.names = FALSE)

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
PLOT_DATA <- RESULTS
PLOT_DATA$label <- factor(PLOT_DATA$label, levels = LABEL_LEVELS)
PALETTE <- c("HbA1c-prediabetes" = "#D55E00", "HbA1c-diabetes" = "#E69F00",
             "eGFR-60" = "#0072B2", "eGFR-90" = "#56B4E9")
subtitle <- sprintf("%s; N = %s; scenario: %s; analytical (seed-free).",
                    if (COHORT_IS_REAL) "Real NHANES 2017-March 2020 (unweighted)" else "SYNTHETIC cohort (not NHANES)",
                    format(N, big.mark = ","), SCENARIO)
max_day <- max(PLOT_DATA$day)
p <- ggplot(PLOT_DATA, aes(x = day, y = pct_misclassified, colour = label)) +
  geom_hline(yintercept = ACCEPT_PCT, linetype = "dashed", colour = "grey25", linewidth = 0.45) +
  geom_line(linewidth = 0.9) +
  annotate("text", x = max_day * 0.985, y = ACCEPT_PCT + 0.45,
           label = "5% acceptability threshold", hjust = 1, vjust = 0, size = 3.1, colour = "grey20") +
  scale_colour_manual(values = PALETTE, breaks = LABEL_LEVELS) +
  scale_x_continuous(breaks = seq(0, max_day, by = 30), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Clinical misclassification from calibration drift (analytical)",
       subtitle = subtitle, x = "Day within calibration cycle",
       y = "Patients misclassified (%)", colour = "Clinical threshold") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.title = element_text(face = "bold"),
        legend.key.width = grid::unit(2.2, "lines"),
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))
ggsave(FIG_PATH, p, width = 9.2, height = 6.4, dpi = 300, bg = "white")

cat("\nFILES WRITTEN\n")
cat(sprintf("  %s\n", FIG_PATH))
cat(sprintf("  %s\n", CSV_PATH))
cat("Run completed successfully.\n")
