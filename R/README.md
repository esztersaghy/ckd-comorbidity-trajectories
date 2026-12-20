# Comorbidity trajectories and kidney function in a secondary-care population

Analysis code for: Sághy E., Weng X., Zemplényi A. *Comorbidity Trajectories and Kidney Function in a Secondary-Care Population: A Multichannel Sequence Analysis of Electronic Health Records.* Biomedicines (revised version, December 2026).

Retrospective electronic health record (EHR) cohort study at the University Medical Centre of Pécs, Hungary (2014–2025). The analysis uses a **two-stage design**:

1. **Kidney function (Stage 1):** Probabilistic broken-stick trajectory (PBST) modelling of chronic eGFR slope and model-estimated eGFR at the last observed time point; SAKIDA algorithm for acute kidney injury (AKI) detection and exclusion; two-stage confirmed CKD index-date and confirmed nadir eGFR definitions.
2. **Comorbidity phenotypes (Stage 2):** Multichannel sequence analysis (MSA) of 5-year pre-index comorbidity trajectories across five BNO disease channels, Ward.D2 hierarchical clustering into **8 phenotypes**, and regression of phenotypes on three kidney outcomes with OLS (HC3 robust SEs) and Tobit models (upper-censored at 90).

**Software:** R 4.3.3. Primary packages: TraMineR, TraMineRextras, WeightedCluster, sandwich, lmtest, AER, lme4, cluster.

**Revision (December 2026):** this version contains the corrected pipeline used for the revised manuscript and the additional analyses requested in peer review (scripts 07 and 07b). See *Changes in the revised version* below.

---

## Authors

- Eszter Sághy <sup>1</sup> (corresponding author)
- Xingran Weng, DrPH, MSW <sup>1</sup>
- Antal Zemplényi, PhD <sup>1,2</sup>

<sup>1</sup> Faculty of Pharmacy, University of Pécs, Pécs, Hungary
<sup>2</sup> Skaggs School of Pharmacy and Pharmaceutical Sciences, University of Colorado, Anschutz Medical Campus, Denver, CO, United States

Corresponding author: Eszter Sághy — saghy.eszter@pte.hu

---

## Repository structure

```
.
├── R/
│   ├── 00_run_all.R                              # Master script (sources 01–07b)
│   ├── 01_egfr_cohort_cleaning_pbst_sakida.R     # Lab cleaning, SAKIDA, PBST, attrition
│   ├── 02_comorbidity_index_nadir_baseline_egfr.R # Comorbidity, index date, nadir, baseline eGFR
│   ├── 03_prescription_drug_flags.R              # Chronic prescription exposure flags
│   ├── 04_msa_clustering_validation_figures.R    # MSA, Ward.D2 k=8, validation figures
│   ├── 05_outcome_regression_diagnostics_tobit.R # OLS/Tobit models + diagnostics
│   ├── 06_pbst_illustrative_figures.R            # Manuscript Figure 2 (PBST trajectory panels)
│   ├── 07_revision_analyses.R                    # Robustness/sensitivity analyses (Tables S4, S6–S13)
│   └── 07b_measurement_density_sensitivity.R     # Measurement-intensity and low-baseline sensitivity
├── config/
│   └── paths.R                                   # Input paths + output dirs (EDIT FIRST)
├── .gitignore
└── README.md
```

> This repository contains **analysis code only**. No patient data, generated tables, or figures are included. The `data/` and `output/` folders are empty placeholders that the scripts populate locally at run time.

---

## Requirements

R **4.3.3** was used for the published results. Install dependencies:

```r
install.packages(c(
  "dplyr", "tidyr", "lubridate", "stringr", "purrr", "readxl", "scales",
  "ggplot2", "patchwork", "gridExtra", "knitr",
  "tableone",
  "TraMineR", "TraMineRextras", "WeightedCluster",
  "psych", "cluster",
  "lmtest", "sandwich",
  "car", "MASS", "moments",
  "AER", "lme4"
))
```

On Apple Silicon, TraMineR-related packages may need compilation; Posit Package Manager binaries are used automatically in script 04 if needed.

---

## Data

### Availability

Patient-level EHR data from the University Medical Centre of Pécs **cannot be shared publicly** due to privacy protection and institutional data-governance rules. This repository provides **analysis code only** — no data, generated tables, or figures are distributed. `config/paths.R` ships as a template with placeholder filenames; users supply their own data locally and point the paths to it.

### Input files

Place exports in `data/` and map filenames in `config/paths.R`:

| `config/paths.R` variable | Expected content | Script |
|---------------------------|------------------|--------|
| `path_lab1`, `path_lab2` | eGFR lab observations (`KKEGFR`, `KKBGFRE`) | 01 |
| `path_location` | Patient residence / `org_patient_id`, `city` | 01 |
| `path_jaras_xlsx` | City → járás lookup | 01 |
| `path_transplant` | Transplant procedure dates | 01 |
| `path_dialysis` | Dialysis procedure dates | 01 |
| `path_demog1`, `path_demog2` | Demographics (`patient_id`, `birth_date`, `gender`, …) | 01 |
| `path_comorbidity` | Diagnoses (`patient_id`, `visit_start_date`, `diagnosis_code`, `disease_name`) | 02 |
| `path_bp` | Blood pressure observations (sensitivity subcohort) | 02 |
| `path_drug_outpatient` | Outpatient prescriptions | 03 |
| `path_drug_inpatient` | Inpatient medications | 03 |

**Drug data:** exports must include a pre-classified `drug_group` column with values `ppi`, `nsaid`, `statin`, `metformin`, `ace_arb`. ATC-to-class mapping is performed **upstream** (not in this repository).

**Comorbidity dates:** script 02 creates `admission_datetime` from `visit_start_date` if the latter is the only date column.

---

## How to run

1. Clone/download this repository.
2. Place input files in `data/`.
3. Edit `config/paths.R` to match your filenames.
4. Set R working directory to the repository root.
5. Run the full pipeline:

```r
source("R/00_run_all.R")
```

Or source scripts individually in order `01` → `07b`. Scripts 06, 07 and 07b can also be run on their own after 05: they reload the objects they need from the checkpoints saved by the earlier scripts.

### Linear run order

| Step | Script | Main outputs |
|------|--------|--------------|
| 01 | `01_egfr_cohort_cleaning_pbst_sakida.R` | `pbst_outcome_final`, `egfr_data_final`; attrition CSV; QC figures |
| 02 | `02_comorbidity_index_nadir_baseline_egfr.R` | `analysis_table_5yr` (+ nadir, baseline eGFR); BNO tables |
| 03 | `03_prescription_drug_flags.R` | `drug_*` flags on `analysis_table_5yr` |
| 04 | `04_msa_clustering_validation_figures.R` | `sequence_data_wide`, `cluster_k8`; MSA figures; manuscript tables |
| 05 | `05_outcome_regression_diagnostics_tobit.R` | Regression CSVs; diagnostic figures |
| 06 | `06_pbst_illustrative_figures.R` | `Figure_2.tif/.png` and panels 2a–2d |
| 07 | `07_revision_analyses.R` | `output/tables/revision/R07_*.csv`, `R07_log.txt` |
| 07b | `07b_measurement_density_sensitivity.R` | `output/tables/revision/R07b_*.csv`, `R07b_log.txt` |

All scripts share one R session; objects persist between steps.

---

## Key analysis parameters

| Component | Parameters |
|-----------|------------|
| SAKIDA AKI | `thr=1.5`, `min_seg_points=3`, `max_seg_days=180`, `min_aki_separation_days=30` |
| PBST | `L_years=3`, `S_years=0.5`, `sd_years=0.75`; slope cap ±15; window slope cap ±20; a final window ending at the last observation is always included |
| Comorbidity / drug chronicity | ≥2 records ≥90 days apart |
| Drug lookback | 5 years pre-index, strictly before `index_date` |
| Confirmed nadir | ±90 days, ≤15 mL/min/1.73m² confirmation; fallback median of 3 lowest |
| Baseline eGFR | Mean of measurements in first 6 months of 5-yr pre-index window (earliest measurement if none) |
| MSA | 5 BNO channels (04,09,10,11,14); OM `indel=0.5`; `ward.D2`; **k=8** phenotypes |
| OLS | HC3 robust standard errors (`sandwich`) |
| Multiplicity | Holm correction across the seven cluster contrasts within each model |
| Primary model | M4 (cluster + age + sex + baseline eGFR); M5 (+ medications) as sensitivity analysis |
| Tobit | Upper censoring at eGFR = 90 (`AER::tobit`, `right=90`) |

---

## Outputs

### Tables (`output/tables/`)

- `cohort_attrition_table.csv`, `nadir_results.csv`, `baseline_egfr_table.csv`
- `bno_major_group_descriptive_hu.csv`, `bno_unmatched_codes.csv`
- `sequence_data_wide.csv`, `analysis_table_5yr.csv`, `demog_full_cohort.csv`
- Manuscript tables: `01_cohort_cluster_sizes.txt` through `12b_regression_slope_subcohort.csv`
- Final models: `final_expected_slope.csv`, `final_pred_mean_egfr_last.csv`, `final_nadir_egfr.csv`, `table_*.csv`
- Revision analyses: `revision/R07_*.csv`, `revision/R07b_*.csv` and their logs

### Figures (`output/figures/`)

- QC: `qc_slope_distribution.png`, `qc_implausible_slopes.png`
- MSA: `msa_dendrogram.png`, `msa_cluster_quality.png`, `msa_chronogram_k8.png`, `msa_index_plot_k8.png`, …
- PBST illustrative (Figure 2): `Figure_2.tif`, `Figure_2.png`, `Figure_2a–d_*.png`
- Diagnostics: `output/figures/diagnostics/*.png`

---


## Changes in the revised version (December 2026)

The following errors were found while re-running the pipeline for the revision and are corrected in this version:

- **PBST window grid (script 01).** The grid of local regression windows did not include a window ending at the last observation, so the model-estimated eGFR at the last observation fell back to the raw last value for almost all patients. A final window ending at the last observation is now always added, and window membership uses a numerical tolerance of 1e-8 years.
- **Confirmed nadir (script 02).** The confirmation step excluded every measurement equal in value to the candidate instead of only the candidate itself. Only the candidate is now excluded.
- **KRT exclusion (script 01).** Transplantation procedure dates were parsed with a two-digit year format; corrected (the cohort size was unaffected).
- **Likelihood-ratio statistics (script 05).** The reported values were −2 × log-likelihood; they are now 2 × (LL_model − LL_null), with the null model fitted to the same observations. Model 4 is the primary model and Holm correction is applied.
- **Figure 2 (script 06).** The illustrative patients are now selected automatically and checked against the analysis data; the nadir is searched only within the pre-index window.

New scripts 07 and 07b contain the robustness and sensitivity analyses added in the revision (cluster quality for k = 2–15, subsampling stability, alternative disease encodings, benchmarking against simpler comorbidity summaries, uncensored and raw-outcome models, measurement-intensity adjustment, inverse-probability-of-selection weighting, a linear mixed-effects model, the confirmed-CKD subgroup with post-index slopes, and descriptive characteristics by cluster).

## License

Released under the MIT License. See the [LICENSE](LICENSE) file for details.

## Contact

Eszter Sághy (corresponding author)
Faculty of Pharmacy, University of Pécs, Pécs, Hungary
Email: saghy.eszter@pte.hu
