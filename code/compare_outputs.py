"""Check that a rerun of the code reproduces every number and table in the manuscript.

usage (from code/):   python compare_outputs.py
Compares what the rerun wrote to outputs/manuscript_inputs/ with what the submitted manuscript prints (reference/):

    outputs/manuscript_inputs/numbers.tex           (notebook 14)  vs  reference/numbers.tex
    outputs/manuscript_inputs/numbers_revision.tex  (notebook 21)  vs  reference/numbers_revision.tex
    outputs/manuscript_inputs/numbers_step.tex      (notebook 26)  vs  reference/numbers_step.tex
    outputs/manuscript_inputs/tables/*.tex          (14, 21, 26)   vs  reference/tables/*.tex

Values are compared as printed, i.e. after rounding to the manuscript's precision.

* identical: the printed value is the same.
* one unit in the last printed digit: a rounding-level difference that floating-point or library differences
  between machines can cause when a value lies next to a rounding boundary.
* Monte Carlo quantities: posterior summaries of the Bayesian spatial models (keys bym.*, ifpri.*, sae.*; tables
  tab_spatial and tab_ifpri). With the package versions in requirements.txt and the same machine type they are
  reproduced exactly (the chains are seeded and run one after the other). On another processor (for example an
  Apple-silicon Mac instead of the x86 machine behind the manuscript), last-bit floating-point differences change
  the Markov chains, and these summaries then differ by Monte Carlo error. They are accepted within a tolerance
  that depends on what the number is (mc_tolerance below):
      effective sample sizes (*.ess)                          relative 50%  (ESS estimates are themselves noisy)
      R-hat (*.rhat, bym.maxrhat)                             0.01
      district counts from posterior probabilities            2 districts   (sae.nabove, sae.nbelow)
      district prevalences (other sae.*, percent scale)       2.0 percentage points (a district interval endpoint
                                                              rests on the tail of 2,000 draws; Bandarban, the
                                                              smallest district sample, moves most)
      odds ratios, correlations and model parameters         0.10
  The bootstrap, permutation and simulation results of notebooks 16-26 use NumPy's seeded generator, which gives
  the same draws on every platform, so they are compared as ordinary numbers.
Exit code 0 when everything is identical or within these tolerances; 1 otherwise.
"""
import re, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
NEW, OLD = ROOT / "outputs" / "manuscript_inputs", ROOT / "reference"
MC_PREFIX = ("bym.", "ifpri.", "sae.")
MC_TABLES = ("tab_spatial.tex", "tab_ifpri.tex")
TABLE_MC_ABS, TABLE_MC_REL = 0.10, 0.50      # table rows carry no key: 0.10 absolute, or 50% for integers >= 100 (ESS)


def mc_tolerance(key):
    """(absolute, relative) tolerance for one Monte Carlo key."""
    if key.endswith(".ess"):
        return 0.0, 0.50
    if key.endswith(".rhat") or key == "bym.maxrhat":
        return 0.01, 0.0
    if key in ("sae.nabove", "sae.nbelow"):
        return 2.0, 0.0
    if key.startswith("sae."):
        return 2.0, 0.0
    return 0.10, 0.0


def read_vals(path):
    vals = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        m = re.match(r"\\valdef\{(.+?)\}\{(.*)\}$", line)
        if m: vals[m.group(1)] = m.group(2)
    return vals


def numbers_with_decimals(s):
    s = s.replace("$-$", "-").replace("{,}", "").replace("$<$", "<")
    return [(float(x), len(x.split(".")[1]) if "." in x else 0) for x in re.findall(r"-?\d+(?:\.\d+)?", s)]


def within_digits(a, b, unit_mult=1.0001):
    na, nb = numbers_with_decimals(a), numbers_with_decimals(b)
    if len(na) != len(nb) or not na: return False
    return all(abs(x - y) <= unit_mult * 10 ** (-dec) + 1e-9 for (x, dec), (y, _) in zip(na, nb))


def within_mc(a, b, abs_tol, rel_tol):
    na, nb = numbers_with_decimals(a), numbers_with_decimals(b)
    if len(na) != len(nb) or not na: return False
    return all(abs(x - y) <= max(abs_tol, rel_tol * abs(x)) + 1e-9 for (x, _), (y, _) in zip(na, nb))


def within_mc_row(a, b):
    na, nb = numbers_with_decimals(a), numbers_with_decimals(b)
    if len(na) != len(nb) or not na: return False
    for (x, dec), (y, _) in zip(na, nb):
        ok = abs(x - y) <= TABLE_MC_ABS + 1e-9 or (dec == 0 and abs(x) >= 100 and abs(x - y) <= TABLE_MC_REL * abs(x))
        if not ok: return False
    return True


bad_total = 0
WRITER = {"numbers.tex": 14, "numbers_revision.tex": 21, "numbers_step.tex": 26}
for name in WRITER:
    if not (NEW / name).exists():
        print(f"{name}: MISSING in the rerun (run notebook {WRITER[name]})"); bad_total += 1; continue
    new, old = read_vals(NEW / name), read_vals(OLD / name)
    same, last, mc_ok, bad, missing = [], [], [], [], []
    for k, v in old.items():
        if k not in new: missing.append(k)
        elif new[k] == v: same.append(k)
        elif k.startswith(MC_PREFIX) and within_mc(v, new[k], *mc_tolerance(k)): mc_ok.append(k)
        elif within_digits(v, new[k]): last.append(k)
        else: bad.append(k)
    extra = sorted(set(new) - set(old))
    print(f"{name}: {len(old)} in the manuscript; {len(same)} identical; {len(last)} differ by one unit in the last digit; "
          f"{len(mc_ok)} Monte Carlo quantities within tolerance; {len(bad)} differ; {len(missing)} missing"
          + (f"; {len(extra)} new in the rerun (not printed)" if extra else ""))
    for k in last: print(f"  last digit   {k}: manuscript {old[k]}  rerun {new[k]}")
    for k in mc_ok: print(f"  Monte Carlo  {k}: manuscript {old[k]}  rerun {new[k]}")
    for k in bad: print(f"  DIFFERENT    {k}: manuscript {old[k]}  rerun {new[k]}")
    for k in missing: print(f"  MISSING      {k}")
    bad_total += len(bad) + len(missing)

tbad = 0
for t in sorted((OLD / "tables").glob("*.tex")):
    n = NEW / "tables" / t.name
    if not n.exists(): print("  table missing in rerun:", t.name); tbad += 1; continue
    a, b = t.read_text(encoding="utf-8"), n.read_text(encoding="utf-8")
    if a == b: continue
    la, lb = a.splitlines(), b.splitlines()
    mc = t.name in MC_TABLES
    rows = [(x, y) for x, y in zip(la, lb) if x != y]
    off = [(x, y) for x, y in rows if not within_digits(x, y) and not (mc and within_mc_row(x, y))]
    if off or len(la) != len(lb):
        tbad += 1; print(f"  table {t.name}: {len(off)} rows differ")
        for x, y in off[:3]: print("    manuscript:", x[:150], "\n    rerun:     ", y[:150])
    else:
        print(f"  table {t.name}: {len(rows)} rows differ only {'by Monte Carlo error' if mc else 'in the last printed digit'}")
print("tables:", f"{tbad} differ" if tbad else "all identical or within the tolerances above")
sys.exit(1 if (bad_total or tbad) else 0)
