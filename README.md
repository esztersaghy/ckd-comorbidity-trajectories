# Pre-diagnostic comorbidity trajectories and kidney function in CKD

Retrospective electronic health record (EHR) cohort study at the University Medical Centre of Pécs, Hungary (2014–2025). The analysis uses a **two-stage design**:

1. **Kidney function (Stage 1):** Probabilistic broken-stick trajectory (PBST) modelling of chronic eGFR slope and model-estimated eGFR at the last observed time point; SAKIDA algorithm for acute kidney injury (AKI) detection and exclusion; two-stage confirmed CKD index-date and confirmed nadir eGFR definitions.
2. **Comorbidity phenotypes (Stage 2):** Multichannel sequence analysis (MSA) of 5-year pre-index comorbidity trajectories across five BNO disease channels, Ward.D2 hierarchical clustering into **8 phenotypes**, and regression of phenotypes on three kidney outcomes with OLS (HC3 robust SEs) and Tobit models (upper-censored at 90).

**Software:** R 4.4.1. Primary packages: TraMineR, TraMineRextras, WeightedCluster, sandwich, lmtest, AER.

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
│   ├── 00_run_all.R                              # Master script (sources 01–06)
│   ├── 01_egfr_cohort_cleaning_pbst_sakida.R     # Lab cleaning, SAKIDA, PBST, attrition
│   ├── 02_comorbidity_index_nadir_baseline_egfr.R # Comorbidity, index date, nadir, baseline eGFR
│   ├── 03_prescription_drug_flags.R              # Chronic prescription exposure flags
│   ├── 04_msa_clustering_validation_figures.R    # MSA, Ward.D2 k=8, validation figures
│   ├── 05_outcome_regression_diagnostics_tobit.R # OLS/Tobit models + diagnostics
│   └── 06_pbst_illustrative_figures.R            # Manuscript PBST trajectory panels
├── config/
│   └── paths.R                                   # Input paths + output dirs (EDIT FIRST)
├── data/                                         # Local input data (not in git)
├── output/
│   ├── tables/                                   # CSV / TXT tables
│   └── figures/                                  # PNG figures (+ diagnostics/ subfolder)
├── .gitignore
└── README.md
```

> This repository contains **analysis code only**. No patient data, generated tables, or figures are included. The `data/` and `output/` folders are empty placeholders that the scripts populate locally at run time.

---

## Requirements

R **4.4.1** recommended. Install dependencies:

```r
install.packages(c(
  "dplyr", "tidyr", "lubridate", "stringr", "purrr", "readxl", "scales",
  "ggplot2", "patchwork", "gridExtra", "knitr",
  "tableone",
  "TraMineR", "TraMineRextras", "WeightedCluster",
  "psych", "cluster",
  "lmtest", "sandwich",
  "car", "MASS", "moments",
  "AER"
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

Or source scripts individually in order `01` → `06`.

### Linear run order

| Step | Script | Main outputs |
|------|--------|--------------|
| 01 | `01_egfr_cohort_cleaning_pbst_sakida.R` | `pbst_outcome_final`, `egfr_data_final`; attrition CSV; QC figures |
| 02 | `02_comorbidity_index_nadir_baseline_egfr.R` | `analysis_table_5yr` (+ nadir, baseline eGFR); BNO tables |
| 03 | `03_prescription_drug_flags.R` | `drug_*` flags on `analysis_table_5yr` |
| 04 | `04_msa_clustering_validation_figures.R` | `sequence_data_wide`, `cluster_k8`; MSA figures; manuscript tables |
| 05 | `05_outcome_regression_diagnostics_tobit.R` | Regression CSVs; diagnostic figures |
| 06 | `06_pbst_illustrative_figures.R` | `pbst_*.png` illustrative panels |

All scripts share one R session; objects persist between steps.

---

## Key analysis parameters

| Component | Parameters |
|-----------|------------|
| SAKIDA AKI | `thr=1.5`, `min_seg_points=3`, `max_seg_days=180`, `min_aki_separation_days=30` |
| PBST | `L_years=3`, `S_years=0.5`, `sd_years=0.75`; slope cap ±15; window slope cap ±20 |
| Comorbidity / drug chronicity | ≥2 records ≥90 days apart |
| Drug lookback | 5 years pre-index, strictly before `index_date` |
| Confirmed nadir | ±90 days, ≤15 mL/min/1.73m² confirmation; fallback median of 3 lowest |
| Baseline eGFR | Mean of measurements in first 6 months of 5-yr pre-index window |
| MSA | 5 BNO channels (04,09,10,11,14); OM `indel=0.5`; `ward.D2`; **k=8** phenotypes |
| OLS | HC3 robust standard errors (`sandwich`) |
| Tobit | Upper censoring at eGFR = 90 (`AER::tobit`, `right=90`) |

---

## Outputs

### Tables (`output/tables/`)

- `cohort_attrition_table.csv`, `nadir_results.csv`, `baseline_egfr_table.csv`
- `bno_major_group_descriptive_hu.csv`, `bno_unmatched_codes.csv`
- `sequence_data_wide.csv`, `analysis_table_5yr.csv`, `demog_full_cohort.csv`
- Manuscript tables: `01_cohort_cluster_sizes.txt` through `12b_regression_slope_subcohort.csv`
- Final models: `final_expected_slope.csv`, `final_pred_mean_egfr_last.csv`, `final_nadir_egfr.csv`, `table_*.csv`

### Figures (`output/figures/`)

- QC: `qc_slope_distribution.png`, `qc_implausible_slopes.png`
- MSA: `msa_dendrogram.png`, `msa_cluster_quality.png`, `msa_chronogram_k8.png`, `msa_index_plot_k8.png`, …
- PBST illustrative: `pbst_Stable___no_progression.png`, etc.
- Diagnostics: `output/figures/diagnostics/*.png`

---

## Citation

If you use this code, please cite:

> Sághy E, Weng X, Zemplényi A. Pre-diagnostic comorbidity trajectories and kidney function in CKD. *Scientific Reports*. 2026. DOI: <!-- TODO: add DOI upon acceptance -->

## License

<!-- TODO: Choose license (e.g., MIT, GPL-3, or all rights reserved). -->

## Contact

Eszter Sághy (corresponding author)
Faculty of Pharmacy, University of Pécs, Pécs, Hungary
Email: eszter.saghy@pte.hu
