# Risk-oriented coupling of measurement uncertainty and allowable total error under calibration drift

Repository: <https://github.com/datascienceadvice/riskuncertainty>

This repository contains the R code, parameter tables, derived results, and public NHANES inputs used to analyse how calibration drift and reagent lot-to-lot variation affect patient risk when measurement uncertainty (MU, ISO/TS 20914) is evaluated against an allowable total error (TEa) limit. The code implements a stochastic error model, derives instantaneous, cycle-averaged, and peak patient risk, evaluates a risk-equivalent coupling factor and an optimal calibration interval, verifies the analytical results by Monte Carlo simulation, and projects the framework onto a real NHANES cohort and published percentage-based verification data.

## Requirements

- R (tested with R 4.3.1; a recent R ≥ 4.0 is recommended)
- `ggplot2` for plots
- `foreign` (recommended, ships with R) or `haven` for reading the NHANES `.xpt` files
- No internet access is required when the cached NHANES files in `data/nhanes_2017_2020/` are present

Most calculations use base R; `data.table`, `dplyr`, `pracma`, `cubature`, and `truncnorm` are not required by the scripts in this repository.

## Repository contents

| File | Description |
|---|---|
| `params_analytes.csv` | Parameter grid: five analytes × three quality scenarios (15 profiles), with `u_cal`, `sigma_rep`, `sigma_lot`, `TE_a`, `MAu`, `drift_beta`, and `T_cal` |
| `risk_analytical.R` | Analytical solver for `R(t | Δ)`, cycle-mean risk, peak risk, and `T_cal*`; prints a 15-profile demonstration table |
| `sim_drift_mc.R` | Monte Carlo engine for linear, diffusive, and jump drift with lot changes; verifies analytical formulas and writes `mc_*.csv` |
| `calc_mu_budget.R` | Practical uncertainty-budget calculator: budget decomposition, `gamma(kappa, alpha)`, `kappa`, `T_cal*`, and a bias-threshold recommendation |
| `nhanes_clinical_analytical.R` | Analytical (seed-free) clinical-reclassification calculation on NHANES 2017–March 2020 |
| `empirical_projection.R` | Projection of published percentage-based verification data onto the risk framework |
| `figures.R` | Builds the four canonical figures in English and Russian at 300 dpi |
| `calc_mu_budget_results.csv` | Output of `calc_mu_budget.R` for all 15 profiles |
| `gamma_kappa_table.csv` | Coupling factor `gamma(kappa, 0.05)` |
| `mc_results.csv` | Monte Carlo verification and blind-spot indicators for the 15 profiles |
| `mc_mode_checks.csv`, `mc_verification.csv` | Supplementary Monte Carlo diagnostics |
| `mc_sodium_profile.csv` | Monte Carlo daily risk profile used for Figure 1 |
| `nhanes_clinical_analytical_results.csv` | NHANES reclassification results by day and clinical threshold |
| `empirical_projection.csv` | Full empirical projection (published verification data) |
| `fig1_risk_within_cycle_{en,ru}.png` | Figure 1: risk and drift within a calibration cycle (sodium, problematic profile) |
| `fig2_nomogram_{en,ru}.png` | Figure 2: coupling nomogram, peak risk `R_peak(kappa, U/TE_a)` |
| `fig3_risk_five_analytes_{en,ru}.png` | Figure 3: risk trajectories for the five problematic profiles |
| `fig4_nhanes_misclassification_{en,ru}.png` | Figure 4: analytical NHANES reclassification curves |
| `data/nhanes_2017_2020/` | Cached CDC NHANES 2017–March 2020 public-use files: `P_DEMO.xpt`, `P_GHB.xpt`, `P_BIOPRO.xpt` |

## Data

- **NHANES:** public, de-identified 2017–March 2020 pre-pandemic files from the US Centers for Disease Control and Prevention (https://wwwn.cdc.gov/nchs/nhanes/). The analysis cohort comprises unweighted adults aged ≥20 years with non-missing HbA1c and serum creatinine (`N = 7,872`). The `.xpt` files are cached locally so that the analysis can run offline.
- **Parameter grid:** `params_analytes.csv` contains 15 illustrative model profiles (five analytes: sodium, creatinine, HbA1c, ALT, TSH; three quality scenarios) calibrated to published ranges from the EFLM Biological Variation Database, CLIA 2024 limits, and published verification reports. `source_note` documents the provenance in each row.
- **Empirical projection:** `empirical_projection.csv` is derived only from published percentage-based verification data: Gu et al. (2022) for sodium, creatinine, and ALT on Roche Cobas 8000 c702, and Gürpınar et al. for HbA1c on Roche cobas c501 and Arkray Adams HA-8180V.

## Running the analysis

Run the scripts from the repository root:

```bash
Rscript risk_analytical.R
Rscript sim_drift_mc.R           # default: 1600 virtual years, 50 patients/day
Rscript calc_mu_budget.R
Rscript nhanes_clinical_analytical.R
Rscript empirical_projection.R
Rscript figures.R
```

`sim_drift_mc.R` accepts command-line options such as `--years=`, `--pat=`, `--seed=`, and `--no-mode-checks`; a full run with the default production settings takes roughly one minute. The Monte Carlo scripts write their outputs to the working directory. `nhanes_clinical_analytical.R` reads `params_analytes.csv` and the cached NHANES files and writes `nhanes_clinical_analytical_results.csv`. `figures.R` reads the derived CSVs and writes the eight canonical PNGs listed above.

Diagnostic files not part of the canonical figure set (`fig_drift_risk.png`, `fig_clinical_misclassification_analytical.png`) are regenerated as side outputs and are ignored by Git.

## Notes

- All analytical and Monte Carlo steps are deterministic given the documented parameter inputs and fixed seeds; the scripts reproduce the CSV outputs in this repository.
- The repository is limited to code, data, derived results, and generated figures. No personal or affiliation metadata is stored in the tracked files.
- The code writes scientific notation with decimal points in CSV outputs; the R default locale must use `.` as the decimal separator for reproducible formatting.
