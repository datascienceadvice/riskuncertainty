#!/usr/bin/env Rscript
# ============================================================================
# figures.R  -- build manuscript figures 1-4 in English (CCLM)
#
# Outputs (300 dpi PNG):
#   fig1_risk_within_cycle_en.png  - sodium problematic: risk and drift
#                                    within a calibration cycle (analytic
#                                    + Monte Carlo daily profile)
#   fig2_nomogram_en.png           - minimax peak risk R_peak vs
#                                    kappa and U/TE_a = 2u_c/TE_a
#   fig3_risk_five_analytes_en.png - risk trajectories for the five
#                                    "problematic" profiles
#   fig4_nhanes_misclassification_en.png - analytic NHANES
#                                    misclassification (N = 7,872)
# ============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

.script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(dirname(normalizePath(sub("^--file=", "", f[[1L]]), mustWork = FALSE)))
  getwd()
}
DIR <- .script_dir()
source(file.path(DIR, "_paths.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a
dir.create(.figure_path(), recursive = TRUE, showWarnings = FALSE)

params <- read.csv(.data_path("params_analytes.csv"), stringsAsFactors = FALSE)
prob <- params[params$scenario == "problematic", , drop = FALSE]

risk_fun <- function(B, TEa, s) 1 - pnorm((TEa - B) / s) + pnorm((-TEa - B) / s)

# ---------------------------------------------------------------- figure 1 ---
make_fig1 <- function(lang) {
  D <- function(en, ru) if (lang == "ru") ru else en
  prof <- read.csv(.table_path("mc_sodium_profile.csv"))
  mcres <- read.csv(.table_path("mc_results.csv"), stringsAsFactors = FALSE)
  na <- prob[prob$analyte == "Sodium (Na)", , drop = FALSE]
  Tn <- na$T_cal; beta <- na$drift_beta; TEa <- na$TE_a
  stot <- sqrt(na$sigma_rep^2 + na$u_cal^2 + na$sigma_lot^2)
  peak_row <- mcres[mcres$analyte == "Sodium (Na)" & mcres$scenario == "problematic" &
                      mcres$drift_mode == "linear", , drop = FALSE]
  peak_val <- peak_row$R_peak_empirical[[1L]]

  phase <- seq(0, Tn, length.out = 401)
  panel_a <- "A.~Risk~P*'('*'|'*E*'|'*' > '*TE[a]*')'"
  panel_b <- "B.~Drift~D*(s)*', % (vs '~phantom()%+-%TE[a]*')'"
  df <- rbind(
    data.frame(panel = panel_a, phase = phase, value = risk_fun(beta * phase, TEa, stot),
               series = D("Analytical", "Аналитическая")),
    data.frame(panel = panel_a, phase = prof$phase, value = prof$risk,
               series = D("MC daily mean", "МК среднее за сутки")),
    data.frame(panel = panel_b, phase = phase, value = beta * phase,
               series = D("Analytical", "Аналитическая"))
  )
  df$panel <- factor(df$panel, levels = c(panel_a, panel_b))
  p <- ggplot(df, aes(x = phase, y = value, colour = series)) +
    geom_line(data = df[df$series != D("MC daily mean", "МК среднее за сутки"), ],
              linewidth = 0.85) +
    geom_point(data = df[df$series == D("MC daily mean", "МК среднее за сутки"), ],
               size = 1.3, alpha = 0.85) +
    geom_point(data = data.frame(panel = factor(panel_a, levels = levels(df$panel)),
                                 phase = Tn, value = peak_val),
               aes(x = phase, y = value), inherit.aes = FALSE,
               shape = 18, size = 3.2, colour = "#7b241c") +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey45") +
    geom_hline(data = data.frame(panel = panel_b, y = c(TEa, -TEa)),
               aes(yintercept = y), inherit.aes = FALSE, linetype = "dashed", colour = "grey45") +
    facet_wrap(~panel, ncol = 1, scales = "free_y", labeller = label_parsed) +
    labs(
      title = "Sodium (Na), problematic scenario: patient risk before recalibration",
      subtitle = bquote(atop(
        "Linear drift " * beta * " = " * .(sprintf("%.4f", beta)) * " %/day, " *
          T[cal] * " = " * .(Tn) * " days, " * TE[a] * " = " * .(sprintf("%.2f", TEa)) *
          "%, " * alpha[crit] * " = 0.05;",
        "MC: 1600 virtual years, 50 patients/day"
      )),
      x = bquote("Day within calibration cycle (phase " * s * ", days)"),
      y = NULL,
      colour = NULL,
      caption = bquote(atop(
        "Upper: analytical " * R * "(" * t * " | " * beta * t * ")" *
          " and Monte Carlo daily mean risk. Lower: drift " * D * "(" * s * ") = " *
          beta * s * " and " * "\u00b1" * TE[a] * ".",
        "MC end-of-cycle point = boundary immediately before recalibration (" *
          s * " = " * T[cal] * ")."
      ))
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", strip.text = element_text(face = "bold"),
          panel.grid.minor = element_blank(), plot.caption = element_text(hjust = 0, size = 8.5))
  ggsave(.figure_path(sprintf("fig1_risk_within_cycle_%s.png", lang)), p,
         width = 10, height = 7.4, dpi = 300, bg = "white")
}

# ---------------------------------------------------------------- figure 2 ---
make_fig2 <- function(lang) {
  D <- function(en, ru) if (lang == "ru") ru else en
  kappa <- seq(0.001, 0.95, length.out = 240)
  y <- seq(0.15, 1.10, length.out = 240)   # y = U/TE_a = 2u_c/TE_a
  g <- expand.grid(kappa = kappa, y = y)
  tea_over_uc <- 2 / g$y                    # TE_a / u_c
  z <- 1 - pnorm((tea_over_uc - sqrt(12 * g$kappa)) / sqrt(1 - g$kappa)) +
    pnorm((-tea_over_uc - sqrt(12 * g$kappa)) / sqrt(1 - g$kappa))
  g$risk <- z
  br <- D("A. Risk boundary 5%", "A. Граница риска 5%")
  p <- ggplot(g, aes(x = kappa, y = y, fill = risk)) +
    geom_raster() +
    geom_contour(aes(z = risk), breaks = 0.05, colour = "black", linewidth = 0.6) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey20", linewidth = 0.45) +
    scale_fill_gradientn(colors = c("#2166ac", "#67a9cf", "#f7f7f7", "#ef8a62", "#b2182b"),
                         limits = c(0, 1), name = bquote("Peak risk " * R[peak])) +
    labs(
      title = bquote("Coupling nomogram: peak risk " * R[peak] * "(" * kappa * ", " *
                       U * "/" * TE[a] * ")"),
      subtitle = bquote("Minimax configuration: all structured variance is directional linear drift, " *
                          u[bias] * " = 0"),
      x = bquote("Structured-variance fraction " * kappa * " = " * v[D] * "/" * u[Rw]^2),
      y = bquote(U * "/" * TE[a] * " = 2" * u[c] * "/" * TE[a]),
      caption = bquote(atop(
        atop(
          "Black curve: " * R[peak] * " = 0.05 boundary (area below-left is acceptable by the risk criterion).",
          "Dashed line at " * U * " = " * TE[a] * ": passes at " * kappa * " = 0 (R = 4.55%) but loses safety as " * kappa * " grows."
        ),
        "The " * gamma * "(" * kappa * ") curve peaks at " * kappa^"*" *
          " = 12/(12 + " * z[0.95]^2 * ") = 0.816; residual noise " *
          sqrt(1 - kappa) * " shrinks."
      ))
    ) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), plot.caption = element_text(hjust = 0, size = 8.2))
  ggsave(.figure_path(sprintf("fig2_nomogram_%s.png", lang)), p,
         width = 9.2, height = 7.0, dpi = 300, bg = "white")
}

# ---------------------------------------------------------------- figure 3 ---
make_fig3 <- function(lang) {
  D <- function(en, ru) if (lang == "ru") ru else en
  nm_ru <- c("Sodium (Na)" = "Натрий (Na)", "Creatinine" = "Креатинин",
             "HbA1c" = "HbA1c", "ALT" = "АЛТ", "TSH" = "ТТГ")
  dfs <- list()
  for (i in seq_len(nrow(prob))) {
    r <- prob[i, ]
    t <- seq(0, r$T_cal, length.out = 240)
    stot <- sqrt(r$sigma_rep^2 + r$u_cal^2 + r$sigma_lot^2)
    rk <- risk_fun(r$drift_beta * t, r$TE_a, stot)
    # root T* where risk = 0.05 (if feasible)
    f <- function(x) risk_fun(r$drift_beta * x, r$TE_a, stot) - 0.05
    Tstar <- NA_real_
    if (f(0) < 0) Tstar <- uniroot(f, c(0, max(r$T_cal, 1) * 5), tol = 1e-10)$root
    lab <- if (lang == "ru") nm_ru[[r$analyte]] else r$analyte
    dfs[[i]] <- data.frame(analyte = lab, t = t, risk = rk,
                           tstar = Tstar, Tcal = r$T_cal,
                           stringsAsFactors = FALSE)
  }
  df <- do.call(rbind, dfs)
  df$t_norm <- df$t / df$Tcal
  df$analyte <- factor(df$analyte, levels = unique(df$analyte))
  df$ts_norm <- df$tstar / df$Tcal
  vlines <- unique(df[, c("analyte", "ts_norm")])
  vlines <- vlines[!is.na(vlines$ts_norm), , drop = FALSE]
  p <- ggplot(df, aes(x = t_norm, y = risk)) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey25", linewidth = 0.45) +
    geom_line(colour = "#1f618d", linewidth = 0.9) +
    geom_vline(data = vlines, aes(xintercept = ts_norm), linetype = "dashed",
               colour = "#c0392b", linewidth = 0.45, inherit.aes = FALSE) +
    facet_wrap(~analyte, ncol = 2, scales = "free_y") +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    labs(
      title = D("Patient risk within the calibration cycle (five problematic profiles)",
                "Динамика риска пациента внутри калибровочного цикла (пять проблемных профилей)"),
      x = bquote("Normalised time in cycle " * t * "/" * T[cal]),
      y = bquote("Risk " * P * "(" * "|" * E * "|" * " > " * TE[a] * ")")
    ) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
          plot.caption = element_text(hjust = 0, size = 8.2))

  legend <- ggplot() +
    xlim(0, 1) + ylim(0, 1) +
    annotate("text", x = 0.04, y = 0.98, hjust = 0, fontface = "bold", size = 2.9,
             label = "Legend and notes") +
    annotate("text", x = 0.04, y = 0.88, hjust = 0, size = 2.6,
             label = expression(R * "(" * t * " | " * beta * t * ")" * " = 1 - " * Phi *
                                  "((" * TE[a] * " - " * beta * t * ")/" * sigma[tot] * ")" * " + " *
                                  Phi * "((" * "-" * TE[a] * " - " * beta * t * ")/" * sigma[tot] * ")")) +
    annotate("text", x = 0.04, y = 0.78, hjust = 0, size = 2.6,
             label = expression(sigma[tot] * " = " * sqrt(sigma[rep]^2 + u[cal]^2 + sigma[lot]^2))) +
    annotate("segment", x = 0.04, xend = 0.19, y = 0.67, yend = 0.67,
             colour = "#1f618d", linewidth = 0.9) +
    annotate("text", x = 0.23, y = 0.67, hjust = 0, size = 2.6,
             label = expression("Risk trajectory " * R * "(" * t * " | " * beta * t * ")")) +
    annotate("segment", x = 0.04, xend = 0.19, y = 0.56, yend = 0.56,
             linetype = "dashed", colour = "grey25", linewidth = 0.45) +
    annotate("text", x = 0.23, y = 0.56, hjust = 0, size = 2.6,
             label = expression("5% threshold (" * alpha * " = 0.05)")) +
    annotate("segment", x = 0.115, xend = 0.115, y = 0.43, yend = 0.51,
             linetype = "dashed", colour = "#c0392b", linewidth = 0.45) +
    annotate("text", x = 0.23, y = 0.47, hjust = 0, size = 2.6,
             label = expression(T[cal]^"*" * "/" * T[cal] * " at " * R[peak] * " = 0.05")) +
    annotate("text", x = 0.04, y = 0.32, hjust = 0, size = 2.6,
             label = "Peak risk 6.3-12.8% exceeds 5% in all profiles,") +
    annotate("text", x = 0.04, y = 0.22, hjust = 0, size = 2.6,
             label = expression("although " * U * " = 2" * u[c] * " \u2264 " *
                                  TE[a] * " formally holds.")) +
    theme_void() +
    theme(plot.background = element_rect(fill = "white", colour = "grey75", linewidth = 0.3))
  p <- p + inset_element(legend, left = 0.53, bottom = 0.02, right = 0.99,
                         top = 0.28, align_to = "panel")
  ggsave(.figure_path(sprintf("fig3_risk_five_analytes_%s.png", lang)), p,
         width = 9.6, height = 7.6, dpi = 300, bg = "white")
}

# ---------------------------------------------------------------- figure 4 ---
make_fig4 <- function(lang) {
  D <- function(en, ru) if (lang == "ru") ru else en
  dat <- read.csv(.table_path("nhanes_clinical_analytical_results.csv"), stringsAsFactors = FALSE)
  dat$series <- ifelse(dat$analyte == "HbA1c",
                       ifelse(abs(dat$threshold - 5.7) < 1e-6, "HbA1c-prediabetes", "HbA1c-diabetes"),
                       ifelse(abs(dat$threshold - 60) < 1e-6, "eGFR-60", "eGFR-90"))
  lev <- c("HbA1c-prediabetes", "HbA1c-diabetes", "eGFR-60", "eGFR-90")
  lab_en <- c("HbA1c-prediabetes" = "HbA1c-prediabetes", "HbA1c-diabetes" = "HbA1c-diabetes",
              "eGFR-60" = "eGFR-60", "eGFR-90" = "eGFR-90")
  lab_ru <- c("HbA1c-prediabetes" = "HbA1c-\u043f\u0440\u0435\u0434\u0438\u0430\u0431\u0435\u0442",
              "HbA1c-diabetes" = "HbA1c-\u0434\u0438\u0430\u0431\u0435\u0442",
              "eGFR-60" = "\u0421\u041a\u0424-60", "eGFR-90" = "\u0421\u041a\u0424-90")
  dat$series <- factor(dat$series, levels = lev)
  labs_ser <- if (lang == "ru") lab_ru else lab_en
  p <- ggplot(dat, aes(x = day, y = pct_misclassified, colour = series)) +
    geom_hline(yintercept = 5, linetype = "dashed", colour = "grey25", linewidth = 0.45) +
    geom_line(linewidth = 0.9) +
    scale_colour_manual(values = c("#D55E00", "#E69F00", "#0072B2", "#56B4E9"),
                        breaks = lev, labels = labs_ser) +
    scale_x_continuous(breaks = seq(0, 180, by = 30), expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.08))) +
    labs(
      title = D("Clinical misclassification from calibration drift (analytical)",
                "\u041a\u043b\u0438\u043d\u0438\u0447\u0435\u0441\u043a\u0430\u044f \u043f\u0435\u0440\u0435\u043a\u043b\u0430\u0441\u0441\u0438\u0444\u0438\u043a\u0430\u0446\u0438\u044f \u0432\u0441\u043b\u0435\u0434\u0441\u0442\u0432\u0438\u0435 \u043a\u0430\u043b\u0438\u0431\u0440\u043e\u0432\u043e\u0447\u043d\u043e\u0433\u043e \u0434\u0440\u0435\u0439\u0444\u0430 (\u0430\u043d\u0430\u043b\u0438\u0442\u0438\u0447\u0435\u0441\u043a\u0438\u0439 \u0440\u0430\u0441\u0447\u0451\u0442)"),
      subtitle = D("Real NHANES 2017-March 2020 (unweighted); N = 7,872; problematic scenario.\nSeed-free analytic calculation.",
                   "\u0420\u0435\u0430\u043b\u044c\u043d\u044b\u0435 NHANES 2017\u2013\u043c\u0430\u0440\u0442 2020 (\u0431\u0435\u0437 \u0432\u0435\u0441\u043e\u0432); N = 7\u00a0872; \u043f\u0440\u043e\u0431\u043b\u0435\u043c\u043d\u044b\u0439 \u0441\u0446\u0435\u043d\u0430\u0440\u0438\u0439.\n\u0410\u043d\u0430\u043b\u0438\u0442\u0438\u0447\u0435\u0441\u043a\u0438\u0439 \u0440\u0430\u0441\u0447\u0451\u0442 \u0431\u0435\u0437 \u0433\u0435\u043d\u0435\u0440\u0430\u0442\u043e\u0440\u0430 \u0441\u043b\u0443\u0447\u0430\u0439\u043d\u044b\u0445 \u0447\u0438\u0441\u0435\u043b."),
      x = D("Day within calibration cycle", "\u0414\u0435\u043d\u044c \u0432\u043d\u0443\u0442\u0440\u0438 \u043a\u0430\u043b\u0438\u0431\u0440\u043e\u0432\u043e\u0447\u043d\u043e\u0433\u043e \u0446\u0438\u043a\u043b\u0430"),
      y = D("Patients misclassified (%)", "\u0414\u043e\u043b\u044f \u043f\u0435\u0440\u0435\u043a\u043b\u0430\u0441\u0441\u0438\u0444\u0438\u0446\u0438\u0440\u043e\u0432\u0430\u043d\u043d\u044b\u0445 \u043f\u0430\u0446\u0438\u0435\u043d\u0442\u043e\u0432 (%)"),
      colour = D("Clinical threshold", "\u041a\u043b\u0438\u043d\u0438\u0447\u0435\u0441\u043a\u0438\u0439 \u043f\u043e\u0440\u043e\u0433")
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", legend.title = element_text(face = "bold"),
          panel.grid.minor = element_blank())
  ggsave(.figure_path(sprintf("fig4_nhanes_misclassification_%s.png", lang)), p,
         width = 9.2, height = 6.4, dpi = 300, bg = "white")
}

for (lang in "en") {
  make_fig1(lang)
  make_fig2(lang)
  make_fig3(lang)
  make_fig4(lang)
  cat("written figures for", lang, "\n")
}

# Additional copies for the submission package (kept under imrad/, which is
# ignored by Git).  This runs in addition to the root-level figure outputs.
submission_fig_dir <- file.path(.project_root(), "imrad", "submission", "figures")
dir.create(submission_fig_dir, recursive = TRUE, showWarnings = FALSE)
figure_files <- c(
  "fig1_risk_within_cycle_en.png",
  "fig2_nomogram_en.png",
  "fig3_risk_five_analytes_en.png",
  "fig4_nhanes_misclassification_en.png"
)
for (f in figure_files) {
  ok <- file.copy(.figure_path(f), file.path(submission_fig_dir, f),
                  overwrite = TRUE)
  if (!ok) warning("Could not copy ", f, " to ", submission_fig_dir)
}
cat("Copied", length(figure_files), "figure files to", submission_fig_dir, "\n")
cat("Done.\n")
