# Code and data for: Maternal symptoms, child feeding and a design ladder for survey associations (2022 Bangladesh DHS)

Reproducible code for two versions of one study by Md Foysal Ahmed, Nabil Ahmed Uthso and Hossein Moradi Rekabdarkolaee:

* a survey-methodology manuscript on the same study (version 1.1.0 of this archive, December 2026; its title is left out here while it is under
  blinded review);
* the medRxiv preprint *Maternal depressive and anxiety symptoms and infant and young child feeding in Bangladesh: assessing community, interviewer and reporting explanations in the 2022 Demographic and Health Survey* (https://doi.org/10.64898/2026.12.17.26370789; version 1.0.0).

Version 1.1.0 adds notebooks 22 to 26 and changes no earlier file of results. One conclusion of the preprint no longer holds: with 20,000 instead of
500 bootstrap replicates (notebook 23), the adjusted p values of the two interviewer steps for minimum meal frequency are 0.06, not 0.04. Licence: MIT for the code (`LICENSE`); CC BY 4.0 for the
aggregate outputs and documentation. Cite as: Ahmed MF, Uthso NA, Moradi Rekabdarkolaee H (2026) Code and data for "Maternal depressive
and anxiety symptoms and infant and young child feeding in Bangladesh". Zenodo. https://doi.org/10.5281/zenodo.25342143 (all versions; version 1.1.0: https://doi.org/10.5281/zenodo.25701086)
(code: https://github.com/mdfoysalahmed1086-hue/BDHS2022_JNS_code)

The archive contains every notebook from the raw DHS files to the last number in the paper, the inputs that may be
shared, the aggregate outputs of a complete reference run, and the printed values of the paper for checking a rerun.
Five restricted files are left out; add them to `data/` and the whole pipeline runs without any change to the code.

## Folder layout

```
BDHS2022_JNS_code/
├── README.md        this file
├── code/            notebooks 00, 00a and 01-26, bdhs_utils.py, revision_utils.py, interviewer_checks.py, fast_ladder.py,
│                    crossed_models.py, sim_tests.py, run_all.py, compare_outputs.py, collect_results.py,
│                    requirements.txt, reproducibility_check.txt
├── data/            README_DATA.md and the six shareable inputs; the five restricted files go here
├── outputs/         results of the reference run (aggregate only); every run writes here
└── reference/       every number (numbers.tex, numbers_revision.tex, numbers_step.tex) and table (tables/) as printed in the papers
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
| c | `python run_all.py` | Executes notebooks 01 to 26 in order, saving each with its outputs; writes every result to `outputs/` | about 113 min |
| d | `python compare_outputs.py` | Compares what the run wrote with what the paper prints (`reference/`: 2,014 + 1,138 + 1485 numbers, 36 tables); exit code 0 = all match | seconds |
| e | `python collect_results.py` (optional) | Writes `results_for_review.zip` (aggregate outputs only, no record-level files) in the top folder | seconds |

`python run_all.py --from 16` reruns notebooks 16 to 26 only, `python run_all.py 14 21 26` only the notebooks that
write the numbers and tables, and `python run_all.py 11 20` the simulations, which need no restricted file.

**Reference run included.** `outputs/` holds the aggregate results of the reference run (8 December 2026; notebooks
14 and 21 rerun on 9 December, 15 and 21 on 15 December, 22 to 26 added on 27 December), so the tables and figures can be inspected without the
DHS files. A new run overwrites them. The cached posterior draws (`*.npz`) are not included, so a new run samples
every Bayesian model again.

## How the numbers get into the paper

No result in the paper is typed by hand. Notebook 14 reads the result files of notebooks 01 to 13 and writes
`outputs/manuscript_inputs/numbers.tex` (one `\valdef{key}{value}` line per number) and 19 tables; notebook 21 does
the same for notebooks 16 to 20 (`numbers_revision.tex` and six tables), and notebook 26 for notebooks 22 to 25 (`numbers_step.tex` and eleven
tables). Notebook 15 draws the figures
of the preprint (`outputs/figures/manuscript/`) and notebook 26 those of the survey-methodology manuscript
(`outputs/figures/design_ladder/`). The manuscript and its supplementary material print each number from these files.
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
test (19: 20261210, 200 permutations), the simulation sensitivity grids (20: 500 surveys per cell), the interviewer checks (22: 20261228 for the
permutation tests), the bootstraps of 20,000 replicates (23: 20261208 for clusters, whose first 500 draws are those of notebook 17, and 20261227 for teams) and the size-and-power
simulations (25). The two chains
of each Bayesian (BYM2) model run one after the other, because parallel chains did not reproduce their own draws. On
an x86-64 machine with the pinned versions a rerun reproduces every printed digit. On another processor (for example
Apple silicon), last-bit floating-point differences change the Markov chains, and the posterior summaries
(Supplementary Tables S21 and S22, the district estimates in Supplementary Figure S3 and the few numbers quoted from
them) differ by Monte Carlo error; `compare_outputs.py` lists them separately and accepts them within a tolerance set
by the kind of quantity (its docstring gives the rule). The first run on a new machine also compiles the Bayesian
models' C code (PyTensor); in our tests that first run changed the draws of the BYM2 model on the 4-nearest-neighbour
graph (OR unchanged at 1.23, interval moved by 0.01–0.02), and every later run reproduced the paper exactly.

## Where each result comes from

Item numbers in the first column are those of the survey-methodology manuscript and its supplement; the second column gives the item in the
medRxiv preprint. Tables are in `reference/tables/`; the manuscript prints them with American spelling. Figures 1-3 and S2 are in
`outputs/figures/design_ladder/`, the others in `outputs/figures/manuscript/`.

| Survey-methodology manuscript | Preprint | Table or figure file | Notebook |
| --- | --- | --- | --- |
| Table 1: key to the ladder | - | written in the paper | none |
| Table 2: pooled associations | Table 2 | `tab_panel` | 08 |
| Table 3: rungs and changes for eight associations | Table S8 | `tab_ladder`, `tab_allchanges` | 08, 23 |
| Figure 1, Table S32: calibrated simulation | Figure 1, Table S23 | `fig_simulation`, `tab_simulation` | 11, 26 |
| Figure 2, Table S9: the design ladder | Figure 2, Table S7 | `fig_ladder`, `tab_ladder` | 08, 26 |
| Figure 3: interviewers and the interviewer step | Figure 3(a) for panel (a) | `fig_interviewer` | 22, 26 |
| Table S3: sample flow; S4: indicators against the final report; S5: characteristics | S2; S3; Table 1 | `tab_flow`, `tab_validation`, `tab_characteristics` | 09, 10; 01; 10 |
| Table S6: prediction versus estimation (ridge) | S4 | `tab_ridge` | 12 |
| Table S7: average marginal differences; S8: binary cutoffs | S5; S6 | `tab_panelpp`; `tab_cutoffs` | 08; 03 |
| Table S10: within- and between-cluster components | S9 | `tab_mundlak` | 08, 10 |
| Figure S2, Table S11: recall items; S12: item sets | Figure 3(b), S10; S11 | `figS_items`, `tab_items`; `tab_itemsets` | 08, 26; 18 |
| Table S13: reporting-volume adjustment; S14: alternative proxies | S12; S13 | `tab_reporting`; `tab_proxyalt` | 08, 13; 18 |
| Table S15: interviewer share of the variance of scores, characteristics and indicators | S14 (one null only: `tab_balance`, notebook 19) | `tab_ivshares` | 22 |
| Table S16: intraclass correlations | - | `tab_icc` | 24 |
| Table S17: changes for all 22 associations, four methods | - | `tab_allchanges` | 23 |
| Table S18: the interviewer step checked with other women; S21: which test of the check can be trusted | - | `tab_stepcheck`; `tab_onsize` | 22 |
| Table S19: correlation of interviewers' shifts | - | `tab_shiftcorr` | 22, 24 |
| Table S20: outcomes measured by biomarker technicians; S22: interviewers' traits | - | `tab_placebo`; `tab_traits` | 22 |
| Table S23: sensitivity; S24: pre-exposure outcomes | S15; S16 | `tab_sensitivity`; `tab_preexposure` | 08, 10; 16 |
| Tables S25, S26, S27, S28: Firth models, sequential adjustment, MDD counts, raw scores | S17-S20 | `tab_firth`, `tab_sequential`, `tab_count`, `tab_raw` | 10 |
| Table S29: spatial models; S30: IFPRI index | S21; S22 | `tab_spatial`; `tab_ifpri` | 07, 08, 09, 10 |
| Table S31: settings of the simulation; S33: sensitivity of the simulation | -; S24 | `tab_simpar`; `tab_simsens` | 26; 20 |
| Table S34: level and power of the tests; S35: when the ladder is informative | - | `tab_power`; `tab_grid` | 25 |
| Figures S1, S3, S4: symptom distributions, specification curve, maps | S1, S2, S3 | `figS_symptoms`, `figS_speccurve`, `figS_maps` | 01, 06, 09 (drawn in 15) |
| Tables S1, S2, S36: analysis map, disclosure items, earlier studies | S1, -, S25 | written in the supplement | none |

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
| `22_interviewer_step_checks` | How households were divided among interviewers; interviewer share of the variance of scores, characteristics and feeding indicators; the check with women outside the child samples, its permutation test and robustness; outcomes measured by biomarker technicians; cross-fitting; correlation of interviewers' shifts; interviewers' traits; scores around the referral threshold. | 3 min |
| `23_changes_between_rungs` | Tests of all 58 changes between rungs: closed form and bootstrap (20,000 replicates), over clusters and over field teams; standard errors of the rungs. | 11 min |
| `24_crossed_models` | Intraclass correlations with interviewers crossed with clusters (linear and logistic), and a joint model of score and indicator. | 18 min |
| `25_size_and_power` | Simulation: how often the tests reject, and when the ladder is informative. No DHS files needed. | 19 min |
| `26_design_ladder_numbers_tables_figures` | Writes `numbers_step.tex`, eleven tables and the figures of the survey-methodology manuscript. | 10 s |

`bdhs_utils.py` holds the shared survey code (design-based GLMs with Taylor-linearized variance over the 16 strata and
674 clusters with domain estimation, average marginal differences in percentage points, within-cluster linear models,
Benjamini–Hochberg). `revision_utils.py` holds the helpers of notebooks 16–26 (samples, the design ladder with
absorbed fixed effects, the Rao–Wu bootstrap). For notebooks 22–25, `interviewer_checks.py` holds the check with other women and the closed-form tests,
`fast_ladder.py` an exact fast version of the bootstraps, `crossed_models.py` the random-effects models and `sim_tests.py` the simulated surveys and tests.

## What is not included, and why

* **The five restricted files.** The DHS Program's terms of use forbid passing its datasets to others without its
  written consent; the data are free to registered users (`data/README_DATA.md`). The GADM licence does not allow the
  district polygons to be redistributed; notebook 00 rebuilds `district_boundaries.gpkg` from the official download.
* **Record-level outputs.** A run writes child-level files (`outputs/analysis_children.parquet`,
  `outputs/survey_frame.parquet`) and fieldworker-level files (`outputs/09_interviewer_deviations.csv`,
  `outputs/interviewer_step/22_shifts.npz`). They derive
  from the DHS files and are left out.
* **Posterior caches** (`outputs/*.npz`), so that a new run samples the Bayesian models again.
* **Before sharing your own rerun,** delete the restricted files from `data/` and the record-level files from
  `outputs/`, or share only the zip written by `collect_results.py`.

## Software

Python 3.13.18; package versions in `code/requirements.txt` (NumPy 2.5.3, pandas 3.0.5, SciPy 1.18.1, statsmodels
0.15.0, scikit-learn 1.9.1, PyMC 6.4.0, PyTensor 3.3.8, ArviZ 1.3.0, GeoPandas 1.2.0, Matplotlib 3.11.2, pyreadstat
1.3.8, Jupyter nbconvert 7.17.2 and ipykernel 7.4.0, among others).
