# Risk-oriented coupling of measurement uncertainty and allowable total error under calibration drift

Repository: <https://github.com/datascienceadvice/riskuncertainty>

This repository contains the R code, parameter tables, derived results, and public NHANES inputs used to analyse how calibration drift and reagent lot-to-lot variation affect patient risk when measurement uncertainty (MU, ISO/TS 20914) is evaluated against an allowable total error (TEa) limit. The code implements a stochastic error model, derives instantaneous, cycle-averaged, and peak patient risk, evaluates a risk-equivalent coupling factor and an optimal calibration interval, verifies the analytical results by Monte Carlo simulation, and projects the framework onto a real NHANES cohort and published percentage-based verification data.

## Requirements

- R (tested with R 4.3.1; a recent R ≥ 4.0 is recommended)
- `ggplot2` for plots
- `patchwork` for the Figure 3 legend/notes inset
- `foreign` (recommended, ships with R) or `haven` for reading the NHANES `.xpt` files
- No internet access is required when the cached NHANES files in `data/nhanes_2017_2020/` are present

Most calculations use base R; `data.table`, `dplyr`, `pracma`, `cubature`, and `truncnorm` are not required by the scripts in this repository.

## Repository layout

```text
scripts/   R analysis and figure scripts
data/      input data (NHANES .xpt files, parameter grid)
tables/    derived result tables (CSV)
figures/   canonical figures (PNG, English, 300 dpi)
```

## Files

### Scripts

| File | Description |
|---|---|
| `scripts/_paths.R` | Internal helper that resolves the repository root and the `data/`, `tables/`, and `figures/` directories |
| `scripts/risk_analytical.R` | Analytical solver for `R(t | Δ)`, cycle-mean risk, peak risk, and `T_cal*`; prints a 15-profile demonstration table |
| `scripts/sim_drift_mc.R` | Monte Carlo engine for linear, diffusive, and jump drift with lot changes; verifies analytical formulas and writes `tables/mc_*.csv` |
| `scripts/calc_mu_budget.R` | Practical uncertainty-budget calculator: budget decomposition, `gamma(kappa, alpha)`, `kappa`, `T_cal*`, and a bias-threshold recommendation |
| `scripts/nhanes_clinical_analytical.R` | Analytical (seed-free) clinical-reclassification calculation on NHANES 2017–March 2020 |
| `scripts/empirical_projection.R` | Projection of published percentage-based verification data onto the risk framework |
| `scripts/figures.R` | Builds the four canonical figures in English at 300 dpi |

### Data

| File | Description |
|---|---|
| `data/params_analytes.csv` | Parameter grid: five analytes × three quality scenarios (15 profiles), with `u_cal`, `sigma_rep`, `sigma_lot`, `TE_a`, `MAu`, `drift_beta`, and `T_cal` |
| `data/nhanes_2017_2020/` | Cached CDC NHANES 2017–March 2020 public-use files: `P_DEMO.xpt`, `P_GHB.xpt`, `P_BIOPRO.xpt` |

### Tables

| File | Description |
|---|---|
| `tables/calc_mu_budget_results.csv` | Output of `calc_mu_budget.R` for all 15 profiles |
| `tables/gamma_kappa_table.csv` | Coupling factor `gamma(kappa, 0.05)` |
| `tables/mc_results.csv` | Monte Carlo verification and blind-spot indicators for the 15 profiles |
| `tables/mc_mode_checks.csv`, `tables/mc_verification.csv` | Supplementary Monte Carlo diagnostics |
| `tables/mc_sodium_profile.csv` | Monte Carlo daily risk profile used for Figure 1 |
| `tables/nhanes_clinical_analytical_results.csv` | NHANES reclassification results by day and clinical threshold |
| `tables/empirical_projection.csv` | Full empirical projection (published verification data) |

### Figures

| File | Description |
|---|---|
| `figures/fig1_risk_within_cycle_en.png` | Figure 1: risk and drift within a calibration cycle (sodium, problematic profile) |
| `figures/fig2_nomogram_en.png` | Figure 2: coupling nomogram, peak risk `R_peak(kappa, U/TE_a)` |
| `figures/fig3_risk_five_analytes_en.png` | Figure 3: risk trajectories for the five problematic profiles |
| `figures/fig4_nhanes_misclassification_en.png` | Figure 4: analytical NHANES reclassification curves |

## Data

- **NHANES:** public, de-identified 2017–March 2020 pre-pandemic files from the US Centers for Disease Control and Prevention (https://wwwn.cdc.gov/nchs/nhanes/). The analysis cohort comprises unweighted adults aged ≥20 years with non-missing HbA1c and serum creatinine (`N = 7,872`). The `.xpt` files are cached locally so that the analysis can run offline.
- **Parameter grid:** `data/params_analytes.csv` contains 15 illustrative model profiles (five analytes: sodium, creatinine, HbA1c, ALT, TSH; three quality scenarios) calibrated to published ranges from the EFLM Biological Variation Database, CLIA 2024 limits, and published verification reports. `source_note` documents the provenance in each row.
- **Empirical projection:** `tables/empirical_projection.csv` is derived only from published percentage-based verification data: Gu et al. (2022) for sodium, creatinine, and ALT on Roche Cobas 8000 c702, and Gürpınar et al. for HbA1c on Roche cobas c501 and Arkray Adams HA-8180V.

## Running the analysis

Run the scripts from the repository root:

```bash
Rscript scripts/risk_analytical.R
Rscript scripts/sim_drift_mc.R           # default: 1600 virtual years, 50 patients/day
Rscript scripts/calc_mu_budget.R
Rscript scripts/nhanes_clinical_analytical.R
Rscript scripts/empirical_projection.R
Rscript scripts/figures.R
```

`sim_drift_mc.R` accepts command-line options such as `--years=`, `--pat=`, `--seed=`, and `--no-mode-checks`; a full run with the default production settings takes roughly one minute. Inputs are read from `data/`; derived tables are written to `tables/` and figures to `figures/`.

`nhanes_clinical_analytical.R` reads `data/params_analytes.csv` and the cached NHANES files in `data/nhanes_2017_2020/`, and writes `tables/nhanes_clinical_analytical_results.csv` plus a diagnostic figure. `figures.R` reads the derived tables and writes the four canonical PNGs in `figures/`; it also copies them to `imrad/submission/figures/` when that local, Git-ignored submission folder exists.

Diagnostic files not part of the canonical figure set (`figures/fig_drift_risk.png`, `figures/fig_clinical_misclassification_analytical.png`) are regenerated as side outputs and are ignored by Git.

## Notes

- All analytical and Monte Carlo steps are deterministic given the documented parameter inputs and fixed seeds; the scripts reproduce the CSV outputs in this repository.
- The repository is limited to code, data, derived results, and generated figures. No personal or affiliation metadata is stored in the tracked files.
- All repository files, code comments, and generated outputs are maintained in English.
- The code writes scientific notation with decimal points in CSV outputs; the R default locale must use `.` as the decimal separator for reproducible formatting.
