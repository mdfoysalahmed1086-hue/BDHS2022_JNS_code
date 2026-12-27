# Data

Everything the analysis reads lives in this folder. Some inputs are included. Others cannot be redistributed and
must be downloaded by the person who reruns the code. The code finds every input here: no path needs editing.
To keep the inputs somewhere else, set the environment variable `BDHS_DATA` to that folder.
Notebook `code/00a_check_environment_and_data.ipynb` checks that every file below is in place.

## The five files you add

The archive ships without five restricted files. Put them directly in this `data/` folder, with exactly these names:

| File | What it is | Where it comes from |
| --- | --- | --- |
| `BDKR81FL.DTA` | DHS children's recode | DHS download `BDKR81DT.ZIP` (section 1 below) |
| `BDIR81FL.DTA` | DHS women's recode | DHS download `BDIR81DT.ZIP` |
| `BDFW81FL.DTA` | DHS fieldworker survey | DHS download `BDFW81DT.ZIP` |
| `BDGE81FL/` | Folder with the GPS cluster shapefile (`BDGE81FL.shp`, `.shx`, `.dbf`, `.prj`; other files in the download may stay) | DHS GPS download `BDGE81FL.ZIP`, unzipped as a folder |
| `district_boundaries.gpkg` | District polygons with DHS district codes | The authors' file, or rebuilt from GADM 4.1 with `code/00_prepare_district_boundaries.ipynb` (section 2 below) |

Nothing else needs to change: every notebook finds its inputs here through relative paths. Run
`code/00a_check_environment_and_data.ipynb` to confirm that all five are in place before `python run_all.py`.

## Included (not restricted)

| File | What it is | Read by |
| --- | --- | --- |
| `district_adjacency.graph` | Neighbour graph of the 64 districts (R-INLA graph format: number of nodes, then one line per district with its index, number of neighbours and their indices). Built from the district polygons. It is the graph used by every BYM2 model. | 07, 09, 10 |
| `district_graph_audit.csv` | Index, DHS district code, polygon name and number of neighbours for each node of the graph. | 07, 09, 10 |
| `district_crosswalk.csv` | GADM district ID (`GID_2`) and name, DHS district code (`sdist`) and graph index. Used by `code/00_prepare_district_boundaries.ipynb` to attach the DHS codes to the GADM polygons. | 00 |
| `ifpri_overall_vulnerability_2024.csv` | IFPRI's overall food-and-nutrition vulnerability score for each of the 64 districts, transcribed from Ahmed et al. (2024), *Food Security and Nutrition in Bangladesh: Evidence-Based Strategies for Advancement*, IFPRI Report, October 2024: Appendix Table A7.2, district ranking by overall food-insecurity score, pp. 287–289 (variables defined in Table A7.1, p. 285; https://hdl.handle.net/10568/159466). | 07, 10 |
| `simulation_calibration.json` | The aggregate calibration targets of the simulation: the distribution of cluster sizes, the SD of PHQ-9, the interviewer share of the within-cluster variance, the prevalence of minimum dietary diversity, and the number of teams and interviewers. Notebook 11 rewrites this file from the DHS data when they are present. Without the DHS data it uses the stored values, so the simulations (notebooks 11, 20 and 25) run without any restricted file. | 11, 16, 20, 25, 26 |
| `infant_cluster_sizes.json` | How many clusters have 1, 2, 3 and more sampled infants (counts only), for the simulation of the infant sample. Notebook 25 rewrites it when the DHS data are present. | 25 |

## Not included: download these before running

### 1. Bangladesh DHS 2022 (restricted: The DHS Program's terms of use forbid redistribution)

Register at https://dhsprogram.com/data/new-user-registration.cfm. Describe the project and request the
**Bangladesh 2022 DHS** standard datasets and its **GPS dataset**. Access is usually granted within a day or two, and
GPS data need the separate consent form shown during the request. Then download the Stata (`.DTA`) versions and
unzip them here:

| Put here | From the DHS download | Contents |
| --- | --- | --- |
| `BDKR81FL.DTA` | `BDKR81DT.ZIP` | Children's recode (births in the 5 years before the survey) |
| `BDIR81FL.DTA` | `BDIR81DT.ZIP` | Individual (women's) recode: PHQ-9 and GAD-7 items, interviewer ID (also read by notebooks 19 and 22 to 24, the interviewer checks) |
| `BDFW81FL.DTA` | `BDFW81DT.ZIP` | Fieldworker survey (interviewer characteristics) |
| `BDGE81FL/` (folder with `BDGE81FL.shp`, `.dbf`, `.shx`, `.prj`) | `BDGE81FL.ZIP` | Displaced GPS coordinates of the 674 survey clusters |

The household recode is not needed.

### 2. District boundaries (GADM: licence does not allow redistribution)

Download the Bangladesh GeoPackage of GADM version 4.1 (`gadm41_BGD.gpkg`) from https://gadm.org/download_country.html.
Put it here, then run the notebook `code/00_prepare_district_boundaries.ipynb` once (open it and run all cells).

This writes `district_boundaries.gpkg` (the GADM district layer plus the DHS district codes), which notebooks 01, 07,
09, 10 and 15 read. The district layer used in the paper is a GADM 4.x layer whose exact release was not recorded.
Its attributes match GADM 4.1, and the script checks that all 64 GADM district IDs match the crosswalk. The BYM2
models do not depend on the polygons, because they use the included `district_adjacency.graph`. The polygons enter
only through the maps, the GPS-in-polygon check (notebook 01), the queen-contiguity audit of the graph and the
nearest-neighbour graph built from district centroids (notebook 10). If a later GADM release has moved a boundary,
those few numbers could differ slightly.

## Expected folder after the downloads

```
data/
  BDKR81FL.DTA  BDIR81FL.DTA  BDFW81FL.DTA  BDGE81FL/
  gadm41_BGD.gpkg  district_boundaries.gpkg            (the second one is written by 00_prepare_district_boundaries.ipynb;
                                                        if you already have district_boundaries.gpkg, gadm41_BGD.gpkg is not needed)
  district_adjacency.graph  district_graph_audit.csv  district_crosswalk.csv
  ifpri_overall_vulnerability_2024.csv  simulation_calibration.json  infant_cluster_sizes.json
```

The analysis writes child-level files (`analysis_children.parquet`, `survey_frame.parquet`) and a fieldworker-level
file (`09_interviewer_deviations.csv`) to `outputs/`. They hold DHS records, so they fall under the same DHS terms and
should not be shared; the archive leaves them out.
