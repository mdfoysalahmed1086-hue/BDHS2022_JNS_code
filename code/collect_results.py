"""Bundle the results to share for review, without any record-level survey data.

usage (from code/, with the .venv active):   python collect_results.py
Writes ../results_for_review.zip containing:
  * outputs/ (aggregate CSV, JSON, figures, LaTeX), EXCLUDING the child-level files
    (analysis_children.parquet, survey_frame.parquet), the fieldworker-level 09_interviewer_deviations.csv
    and any other .parquet/.dta/.npz file;
  * the executed notebooks 00a, 14 and 16-26 and run_log.txt;
  * the full output of compare_outputs.py (compare_outputs.txt).
"""
import pathlib, subprocess, sys, zipfile

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
ZIP = ROOT / "results_for_review.zip"
BLOCK = {".parquet", ".dta", ".npz", ".sav", ".csv.gz"}
# record-level files: children (DHS recodes) and fieldworkers (one row per interviewer, from BDFW81FL)
RECORD_LEVEL = ("analysis_children", "survey_frame", "09_interviewer_deviations")

cmp_ = subprocess.run([sys.executable, "compare_outputs.py"], capture_output=True, text=True, cwd=HERE)
(OUT / "compare_outputs.txt").write_text(cmp_.stdout + "\n" + cmp_.stderr + f"\nexit code {cmp_.returncode}\n")

n = 0
with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
    for p in sorted(OUT.rglob("*")):
        if p.is_file() and p.suffix.lower() not in BLOCK and not any(k in p.name for k in RECORD_LEVEL):
            z.write(p, p.relative_to(ROOT)); n += 1
    for p in sorted(HERE.glob("*.ipynb")):
        if p.name.startswith(("00a", "14", "16", "17", "18", "19", "20", "21", "22", "23", "24", "25", "26")):
            z.write(p, p.relative_to(ROOT)); n += 1
print(f"wrote {ZIP} ({n} files). compare_outputs exit code: {cmp_.returncode}")
