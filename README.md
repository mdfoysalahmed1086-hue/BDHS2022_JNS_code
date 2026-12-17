# Code and data for: Maternal depressive and anxiety symptoms and infant and young child feeding in Bangladesh

Reproducible code for the manuscript *Maternal depressive and anxiety symptoms and infant and young child feeding in
Bangladesh: assessing community, interviewer and reporting explanations in the 2022 Demographic and Health Survey*
(submitted to the *Journal of Nutritional Science*). Authors: Md Foysal Ahmed, Nabil Ahmed Uthso and
Hossein Moradi Rekabdarkolaee. Licence: MIT for the code (`LICENSE`); CC BY 4.0 for the aggregate outputs and documentation.
Cite as: Ahmed MF, Uthso NA, Moradi Rekabdarkolaee H (2026) Code and data for "Maternal depressive and anxiety
symptoms and infant and young child feeding in Bangladesh". Zenodo. https://doi.org/10.5281/zenodo.25342144 (code: https://github.com/mdfoysalahmed1086-hue/BDHS2022_JNS_code)

The archive contains every notebook from the raw DHS files to the last number in the paper, the inputs that may be
shared, the aggregate outputs of a complete reference run, and the printed values of the paper for checking a rerun.
Five restricted files are left out; add them to `data/` and the whole pipeline runs without any change to the code.

## Folder layout

```
BDHS2022_JNS_code/
├── README.md        this file
├── code/            notebooks 00, 00a and 01-21, bdhs_utils.py, revision_utils.py, run_all.py, compare_outputs.py,
│                    collect_results.py, requirements.txt, reproducibility_check.txt
├── data/            README_DATA.md and the five shareable inputs; the five restricted files go here
├── outputs/         results of the reference run (aggregate only); every run writes here
└── reference/       every number (numbers.tex, numbers_revision.tex) and table (tables/) as printed in the paper
```

## Running everything from start to finish

**1. Add the five restricted files to `data/`** (sources and download steps: `data/README_DATA.md`):

```
data/BDKR81FL.DTA              DHS children's recode
data/BDIR81FL.DTA              DHS women's recode
data/BDFW81FL.DTA              DHS fieldworker survey
data/BDGE81FL/                 DHS GPS clusters: the unzipped folder holding BDGE81FL.shp, .shx, .dbf and .prj
data/district_boundaries.gpkg  district polygons with DHS codes (or build it from GADM 4.1 with notebook 00)
```

The DHS files are free to registered users whose research project the DHS Program approves (https://dhsprogram.com);
the GPS file needs a separate request.

**2. Set up Python once** (Python 3.13; the exact package versions are pinned):

```bash
cd BDHS2022_JNS_code
python3.13 -m venv .venv
source .venv/bin/activate                    # Windows: .venv\Scripts\activate
python -m pip install --upgrade pip
python -m pip install -r code/requirements.txt
```

**3. Run, in this order** (all commands from `code/`):

| Step | Command | What it does | Time (x86, 2 cores) |
| --- | --- | --- | --- |
| a | run `00a_check_environment_and_data.ipynb` (or `python -m jupyter nbconvert --to notebook --execute --inplace 00a_check_environment_and_data.ipynb`) | Checks Python, the package versions and every input file | seconds |
| b | only if you start from the GADM download: run `00_prepare_district_boundaries.ipynb` | Writes `data/district_boundaries.gpkg` | seconds |
| c | `python run_all.py` | Executes notebooks 01 to 21 in order, saving each with its outputs; writes every result to `outputs/` | about 62 min |
| d | `python compare_outputs.py` | Compares what the run wrote with what the paper prints (`reference/`: 2,014 + 1,138 numbers, 25 tables); exit code 0 = all match | seconds |
| e | `python collect_results.py` (optional) | Writes `results_for_review.zip` (aggregate outputs only, no record-level files) in the top folder | seconds |

`python run_all.py --from 16` reruns notebooks 16 to 21 only, `python run_all.py 14 21` only the two notebooks that
write the paper's numbers and tables, and `python run_all.py 11 20` the simulations, which need no restricted file.

**Reference run included.** `outputs/` holds the aggregate results of the reference run (8 December 2026; notebooks
14 and 21 rerun on 9 December and 15 and 21 on 15 December), so the tables and figures can be inspected without the
DHS files. A new run overwrites them. The cached posterior draws (`*.npz`) are not included, so a new run samples
every Bayesian model again.

## How the numbers get into the paper

No result in the paper is typed by hand. Notebook 14 reads the result files of notebooks 01 to 13 and writes
`outputs/manuscript_inputs/numbers.tex` (one `\valdef{key}{value}` line per number) and 19 tables; notebook 21 does
the same for notebooks 16 to 20 (`numbers_revision.tex` and six tables). Notebook 15 draws the figures
(`outputs/figures/manuscript/`). The manuscript and its supplementary material print each number from these files.
`reference/` holds the files as printed in the submitted paper, and `compare_outputs.py` compares a rerun with them.

## Checks

* **Full run from scratch** (x86-64 Linux, 2 cores): with only the five restricted files added, notebooks 01–21 ran
  without error in 62 minutes. All 2,014 numbers in `numbers.tex`, all 1,138 in `numbers_revision.tex` and all 25
  tables were identical to the paper's, and the figures were pixel-identical (`compare_outputs.py` exit code 0).
* **Apple-silicon Mac:** every number not from the Bayesian models was identical; the Bayesian summaries differed by
  Monte Carlo error within the tolerances of `compare_outputs.py`.
* Details and run logs: `code/reproducibility_check.txt`.

**Randomness.** Every random step has a fixed seed: cross-fitting and bootstrap splits, the simulation (seed
20261203, 1,000 replicates per scenario), the MCMC samplers, the rung-difference bootstrap (notebook 17: seed
20261208, 500 Rao–Wu replicates), the proxy bootstrap (18: 20261209, 300 replicates), the interviewer permutation
test (19: 20261210, 200 permutations) and the simulation sensitivity grids (20: 500 surveys per cell). The two chains
of each Bayesian (BYM2) model run one after the other, because parallel chains did not reproduce their own draws. On
an x86-64 machine with the pinned versions a rerun reproduces every printed digit. On another processor (for example
Apple silicon), last-bit floating-point differences change the Markov chains, and the posterior summaries
(Supplementary Tables S21 and S22, the district estimates in Supplementary Figure S3 and the few numbers quoted from
them) differ by Monte Carlo error; `compare_outputs.py` lists them separately and accepts them within a tolerance set
by the kind of quantity (its docstring gives the rule). The first run on a new machine also compiles the Bayesian
models' C code (PyTensor); in our tests that first run changed the draws of the BYM2 model on the 4-nearest-neighbour
graph (OR unchanged at 1.23, interval moved by 0.01–0.02), and every later run reproduced the paper exactly.

## Where each result comes from

| In the paper | Table file (`reference/tables/`) or figure (`outputs/figures/manuscript/`) | Notebook |
| --- | --- | --- |
| Table 1: characteristics by PHQ-9 band | `tab_characteristics` | 10 |
| Table 2: the eleven indicators, PHQ-9 and GAD-7 | `tab_panel` | 08 |
| Figure 1; Supplementary Table S23: calibrated simulation of the design ladder | `fig_simulation`, `tab_simulation` | 11 |
| Figure 2; Supplementary Table S7: the design ladder | `fig_ladder`, `tab_ladder` | 08 |
| Figure 3; Supplementary Table S10: interviewer deviations and the 25 recall items | `fig_measurement`, `tab_items` | 08, 09 |
| Supplementary Table S1: analysis map | written in the supplement | none |
| S2: sample flow; S3: indicators against the DHS final report | `tab_flow`, `tab_validation` | 09, 10; 01 |
| S4: prediction versus estimation (ridge) | `tab_ridge` | 12 |
| S5: average marginal differences in percentage points | `tab_panelpp` | 08 |
| S6: binary cut-offs | `tab_cutoffs` | 03 |
| S8: bootstrap intervals for the changes between rungs, with Benjamini–Hochberg *q* | `tab_rungdiff` | 17, 21 |
| S9: within- and between-cluster components, conditional logit, district Mundlak | `tab_mundlak` | 08, 10 |
| S11: over-endorsement by item set | `tab_itemsets` | 18 |
| S12: reporting-volume adjustment and the uniform over-reporting benchmark | `tab_reporting` | 08, 13 |
| S13: rung 4 under alternative proxies | `tab_proxyalt` | 18 |
| S14: interviewer-assignment balance (permutation test) | `tab_balance` | 19 |
| S15: extended covariates, joint scores, E-values, robustness values | `tab_sensitivity` | 08, 10 |
| S16: pre-exposure outcomes | `tab_preexposure` | 16 |
| S17: Firth models; S18: sequential adjustment; S19: MDD counts; S20: raw-score contrasts | `tab_firth`, `tab_sequential`, `tab_count`, `tab_raw` | 10 |
| S21: BYM2 models and Spatial+; S22: IFPRI vulnerability index | `tab_spatial`, `tab_ifpri` | 07, 08, 09, 10 |
| S24: sensitivity of the simulation | `tab_simsens` | 20 |
| S25: earlier studies | written in the supplement | none |
| Supplementary Figures S1–S3: symptom distributions, specification curve, district maps | `figS_symptoms`, `figS_speccurve`, `figS_maps` | 01, 06, 09 (drawn in 15) |

## Notebooks

| Notebook | What it does | Run time (x86, 2 cores) |
| --- | --- | --- |
| `00a_check_environment_and_data` | Checks the Python version, the package versions and every input file in `data/`. | seconds |
| `00_prepare_district_boundaries` | Adds the DHS district codes to the GADM district layer and writes `data/district_boundaries.gpkg` (run once). | seconds |
| `01_build_analysis_data_from_raw_DHS` | Builds the analysis file from the raw DHS recodes: samples, PHQ-9 and GAD-7, the 2021 IYCF indicators and covariates; checks the indicators against the DHS final report. | 7 s |
| `02_replicate_manuscript_results` | Independent design-based re-estimation; double/debiased machine learning (cluster-grouped cross-fitting). | 12 min |
| `03_full_IYCF_indicator_panel` | The eleven-indicator panel and binary cut-offs. | 6 s |
| `04_confounding_within_cluster_interviewer_sensitivity` | Within-cluster and interviewer fixed effects, conditional logit, Mundlak decomposition, extended covariates, E-values, robustness values. | 19 s |
| `05_measurement_reporting_and_mechanisms` | PHQ-9 against each recall item, reporting-volume adjustment, pre-exposure outcomes. | 8 s |
| `06_specification_curve_multiverse` | Specification curve (216 specifications) with a null-imposed cluster bootstrap. | 7 s |
| `07_spatial_BYM2_small_area_and_IFPRI` | BYM2 models, prior and weighting variants, district prevalence, IFPRI index. | 21 min |
| `08_manuscript_tables_and_figures` | Per-5-point estimates behind the tables: panel, design ladder, interviewer variance, recall items, reporting adjustment, sensitivity. | 35 s |
| `09_publication_figures_and_extra_inputs` | Sample flow, interviewer deviations, district small-area estimates. | 4 min |
| `10_reviewer_requested_analyses` | Further analyses added during internal review (one section per question). | 7 min |
| `11_simulation_design_ladder` | Calibrated simulation of the design ladder (6 scenarios × 1,000 replicates). No DHS files needed. | 55 s |
| `12_prediction_versus_estimation` | Ridge models with and without PHQ-9, cluster bootstrap. | 69 s |
| `13_reporting_inflation_bound` | The uniform over-reporting benchmark. | 4 s |
| `14_manuscript_numbers_and_tables` | Writes `numbers.tex` and 19 tables. | 4 s |
| `15_manuscript_figures` | Draws the figures at their printed width, panels labelled (a), (b), (c). | 28 s |
| `16_revision_corrections_and_preexposure` | Corrected counts and labels; the pre-exposure table. | 5 s |
| `17_ladder_rung_differences_bootstrap` | Rao–Wu bootstrap of every rung together: intervals for the changes between rungs. | 5 min |
| `18_reporting_proxy_alternatives` | Over-endorsement by item set; rung 4 under four alternative proxies. | 6 min |
| `19_interviewer_assignment_balance` | Interviewer share of variance for characteristics the interview cannot change, against a permutation null. | 28 s |
| `20_simulation_sensitivity` | Simulation sensitivity: proxy reliability, artefact strengths, a proxy that counts real feeding, non-random assignment. No DHS files needed. | 3 min |
| `21_revision_numbers_and_tables` | Writes `numbers_revision.tex` and six tables, including Benjamini–Hochberg *q*-values for the changes between rungs. | 4 s |

`bdhs_utils.py` holds the shared survey code (design-based GLMs with Taylor-linearized variance over the 16 strata and
674 clusters with domain estimation, average marginal differences in percentage points, within-cluster linear models,
Benjamini–Hochberg). `revision_utils.py` holds the helpers of notebooks 16–21 (samples, the design ladder with
absorbed fixed effects, the Rao–Wu bootstrap).

## What is not included, and why

* **The five restricted files.** The DHS Program's terms of use forbid passing its datasets to others without its
  written consent; the data are free to registered users (`data/README_DATA.md`). The GADM licence does not allow the
  district polygons to be redistributed; notebook 00 rebuilds `district_boundaries.gpkg` from the official download.
* **Record-level outputs.** A run writes child-level files (`outputs/analysis_children.parquet`,
  `outputs/survey_frame.parquet`) and a fieldworker-level file (`outputs/09_interviewer_deviations.csv`). They derive
  from the DHS files and are left out.
* **Posterior caches** (`outputs/*.npz`), so that a new run samples the Bayesian models again.
* **Before sharing your own rerun,** delete the restricted files from `data/` and the record-level files from
  `outputs/`, or share only the zip written by `collect_results.py`.

## Software

Python 3.13.18; package versions in `code/requirements.txt` (NumPy 2.5.3, pandas 3.0.5, SciPy 1.18.1, statsmodels
0.15.0, scikit-learn 1.9.1, PyMC 6.4.0, PyTensor 3.3.8, ArviZ 1.3.0, GeoPandas 1.2.0, Matplotlib 3.11.2, pyreadstat
1.3.8, Jupyter nbconvert 7.17.2 and ipykernel 7.4.0, among others).
