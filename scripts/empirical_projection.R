#!/usr/bin/env Rscript
# ============================================================================
# empirical_projection.R  (corrected version)
#
# Projects published ISO/TS 20914 measurement-uncertainty data in PERCENT on
# clinical analyzers into the risk-oriented coupling framework.
#
# Only strictly percentage-based sources are used:
#   - Gu et al. (2022), Ann Lab Med 42(6):630-637, Table 1:
#     %U_rel_tot (expanded, k=2) for Na, creatinine, ALT on Roche Cobas 8000
#     c702 (L1 and L2). u_c0 = %U_rel_tot / 2.
#   - Gürpınar et al. (2026), Clin Chim Acta 580:122868: HbA1c on Roche
#     cobas c501 and Arkray Adams HA-8180V, with u_cal and u_c (u_c0) in %,
#     u_Rw = sqrt(u_c^2 - u_cal^2).
#
# NOTE: Wadhwa et al. (2025) reports u_Rw from the SD of IQC data in ABSOLUTE
# concentration units (mmol/L, mg/dL, U/L, mIU/L), not %, so it is NOT used
# for percentage-based calculations here (see manuscript §4.6).
#
# For rows with only u_c0 (Gu et al.), an effective structured fraction
# kappa_eff is applied to u_c0^2 (equivalently the minimax formula (9) with
# kappa_drift = kappa_eff, i.e. u_cal << u_Rw, the usual situation on such
# chemistry platforms):
#   B_max = sqrt(12*kappa_eff) * u_c0,  sigma_tot = sqrt(1-kappa_eff) * u_c0.
# For HbA1c rows with separate u_cal and u_Rw:
#   B_max = sqrt(12*kappa) * u_Rw,  sigma_tot = sqrt(u_cal^2+(1-kappa)*u_Rw^2).
#
# T* solves R_peak(B*) = alpha at sigma_tot:
#   R_peak(B) = 1 - Phi((TE_a - B)/sigma_tot) + Phi((-TE_a - B)/sigma_tot)
# and is reported for reference interval T_ref = 30 days: T* = T_ref*B*/B_max.
# ============================================================================
.script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]),
                                mustWork = FALSE)))
  }
  getwd()
}
source(file.path(.script_dir(), "_paths.R"))

alpha <- 0.05
T_ref <- 30

R_peak <- function(B, TEa, s) 1 - pnorm((TEa - B)/s) + pnorm((-TEa - B)/s)

solve_Bstar <- function(TEa, s) {
  if (R_peak(0, TEa, s) >= alpha) return(NA_real_)   # infeasible even at B=0
  hi <- TEa + 10*s
  while (R_peak(hi, TEa, s) < alpha) hi <- hi + max(1, s)
  uniroot(function(B) R_peak(B, TEa, s) - alpha, c(0, hi), tol = 1e-10)$root
}

# ---- input rows -------------------------------------------------------------
# type = "uc0" : only u_c0 known (Gu 2022); kappa acts on u_c0^2
# type = "split": u_cal and u_Rw known (Gürpınar 2026)
rows <- data.frame(
  system = c(
    "Roche Cobas 8000 c702","Roche Cobas 8000 c702",
    "Roche Cobas 8000 c702","Roche Cobas 8000 c702",
    "Roche Cobas 8000 c702","Roche Cobas 8000 c702",
    "Roche Cobas 8000 c702","Roche Cobas 8000 c702",
    "Roche cobas c501","Arkray Adams HA-8180V"),
  analyte = c("Na","Na","Na","Na","Creatinine","Creatinine","ALT","ALT",
              "HbA1c","HbA1c"),
  level = c("L1","L2","L1","L2","L1","L2","L1","L2","L3","L3"),
  type = c("uc0","uc0","uc0","uc0","uc0","uc0","uc0","uc0","split","split"),
  u_cal = c(NA,NA,NA,NA,NA,NA,NA,NA,2.35,1.75),
  u_Rw  = c(NA,NA,NA,NA,NA,NA,NA,NA,2.948,1.743),
  u_c0  = c(1.557/2, 1.368/2, 1.557/2, 1.368/2, 5.847/2, 4.345/2,
            8.010/2, 2.591/2, 3.77, 2.47),
  TE_a  = c(1.1,1.1, 2.86,2.86, 10,10, 15,15, 3.0,3.0),
  TE_label = c("biological 1.1%","biological 1.1%","CLIA 2.86%","CLIA 2.86%",
               "grid 10%","grid 10%","grid 15%","grid 15%",
               "grid 3.0%","grid 3.0%"),
  source = c(rep("Gu 2022",8), rep("Gürpınar 2026",2)),
  stringsAsFactors = FALSE
)

out <- rows
out$pass_2uc_TEa <- (2*out$u_c0 <= out$TE_a)

for (k in c(0.2, 0.5)) {
  nm <- paste0("k", k)
  Bmax <- ifelse(out$type == "uc0",
                 sqrt(12*k)*out$u_c0,
                 sqrt(12*k)*out$u_Rw)
  sig  <- ifelse(out$type == "uc0",
                 sqrt(1-k)*out$u_c0,
                 sqrt(out$u_cal^2 + (1-k)*out$u_Rw^2))
  Bstar <- mapply(function(TEa, s) solve_Bstar(TEa, s), out$TE_a, sig)
  h <- Bstar / Bmax
  Ts <- T_ref * h
  out[[paste0("Bmax_", nm)]] <- Bmax
  out[[paste0("sigtot_", nm)]] <- sig
  out[[paste0("Rpeak_at_Tref_", nm)]] <- mapply(function(B, TEa, s) R_peak(B, TEa, s),
                                                Bmax, out$TE_a, sig)
  out[[paste0("Bstar_", nm)]] <- Bstar
  out[[paste0("Tstar_", nm)]] <- Ts
  # infeasible -> 0
  infeas <- is.na(Ts)
  out[[paste0("Tstar_", nm)]][infeas] <- 0
  out[[paste0("Rpeak_at_Tref_", nm)]][is.na(out[[paste0("Rpeak_at_Tref_", nm)]])] <- NA
}

show <- data.frame(
  row.names = NULL,
  system = out$system, analyte = out$analyte, level = out$level,
  u_cal = out$u_cal, u_Rw = out$u_Rw, u_c0 = round(out$u_c0, 3),
  TE_a = out$TE_a, TE_label = out$TE_label,
  pass = out$pass_2uc_TEa,
  Tstar_k0.2 = round(out$Tstar_k0.2, 1),
  Tstar_k0.5 = round(out$Tstar_k0.5, 1),
  Rpeak0.5 = round(out$Rpeak_at_Tref_k0.5, 3)
)
print(show, row.names = FALSE, digits = 4)
out_path <- .table_path("empirical_projection.csv")
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write.csv(out, out_path, row.names = FALSE)
cat("\nWritten", out_path, "(corrected, percentage-only)\n")
