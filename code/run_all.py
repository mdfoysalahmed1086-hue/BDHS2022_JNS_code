"""Run the notebooks in order, saving each one with its outputs (so you can open it in VS Code afterwards).

usage (from the code/ folder, with the .venv active):
    python run_all.py                 # notebooks 01-26 (00 and 00a are run by hand once)
    python run_all.py 08 14 15        # selected notebooks
    python run_all.py --from 16       # 16 onwards (the revision and interviewer-step notebooks)
    python run_all.py 14 21 26        # only the notebooks that write the manuscript's numbers and tables

Every notebook runs on this Python (the .venv), through a private kernel definition, so another Jupyter
installation on the machine cannot be picked up by mistake. The log goes to ../outputs/run_log.txt.
"""
import json, os, pathlib, subprocess, sys, tempfile, time, datetime

HERE = pathlib.Path(__file__).resolve().parent
LOG = HERE.parent / "outputs" / "run_log.txt"; LOG.parent.mkdir(exist_ok=True)

nbs = sorted(p for p in HERE.glob("[012][0-9]_*.ipynb") if not p.name.startswith("00"))
args = sys.argv[1:]
if args[:1] == ["--from"]:
    nbs = [p for p in nbs if p.name[:2] >= args[1]]
elif args:
    nbs = [p for p in nbs if p.name[:2] in args]
if not nbs:
    sys.exit("no notebooks selected")

# private kernelspec that points at this interpreter
kdir = pathlib.Path(tempfile.mkdtemp()) / "kernels" / "bdhs-run"; kdir.mkdir(parents=True)
json.dump({"argv": [sys.executable, "-m", "ipykernel_launcher", "-f", "{connection_file}"],
           "display_name": "bdhs-run", "language": "python"}, open(kdir / "kernel.json", "w"))
env = dict(os.environ, JUPYTER_PATH=str(kdir.parent.parent) + os.pathsep + os.environ.get("JUPYTER_PATH", ""))

for nb in nbs:
    t0 = time.time()
    r = subprocess.run([sys.executable, "-m", "jupyter", "nbconvert", "--to", "notebook", "--execute", "--inplace",
                        "--ExecutePreprocessor.timeout=-1", "--ExecutePreprocessor.kernel_name=bdhs-run", str(nb)],
                       capture_output=True, text=True, cwd=HERE, env=env)
    msg = (f"{datetime.datetime.now():%Y-%m-%d %H:%M}  {nb.name:58s} "
           f"{'OK' if r.returncode == 0 else 'FAILED'}  {time.time() - t0:7.0f} s")
    print(msg, flush=True)
    with LOG.open("a") as fh:
        fh.write(msg + "\n")
        if r.returncode:
            fh.write(r.stderr[-6000:] + "\n")
    if r.returncode:
        print(r.stderr[-6000:]); sys.exit(1)
print("done. To compare with the manuscript: python compare_outputs.py")
