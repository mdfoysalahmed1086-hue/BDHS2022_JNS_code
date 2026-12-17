"""Shared helpers for the BDHS 2022 maternal symptoms and child feeding notebooks.

Design-based (Taylor-linearisation) regression that mirrors R `survey::svyglm`
on a domain (subset) design:
  * point estimates = weighted GLM (pseudo-likelihood) on the domain records;
  * variance = sandwich A^-1 B A^-1, where B is the between-PSU-within-stratum
    variance of PSU score totals. PSUs of the full survey frame that have no
    domain records keep a zero score total, so they still count in n_h
    (this is what R does after `subset()` of a full design);
  * t reference with df = (#domain PSUs - #domain strata) + 1 - p, which is
    R's `df.residual()` for a subset svyglm.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

# ---------------------------------------------------------------- paths
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
import os
DATA_DIR = Path(os.environ.get("BDHS_DATA", PROJECT / "data"))       # inputs: see data/README_DATA.md
OUT_DIR = Path(os.environ.get("BDHS_OUT", PROJECT / "outputs"))      # every result is written here
OUT_DIR.mkdir(parents=True, exist_ok=True)
try:
    from IPython.display import display   # notebooks use display(); plain-Python runs fall back to print
except ImportError:
    display = print


# ---------------------------------------------------------------- design
class SurveyFrame:
    """Full survey frame: one row per record with psu, stratum, weight."""

    def __init__(self, psu, stratum, weight):
        self.psu = np.asarray(psu)
        self.stratum = np.asarray(stratum)
        self.weight = np.asarray(weight, dtype=float)
        # PSU -> stratum map and PSUs per stratum over the whole frame
        ps = pd.DataFrame({"psu": self.psu, "stratum": self.stratum}).drop_duplicates()
        assert not ps.psu.duplicated().any(), "PSU ids must be unique across strata"
        self.psu_stratum = ps.set_index("psu")["stratum"]
        self.n_h = ps.groupby("stratum").size()


def _score_variance(U, psu, frame: SurveyFrame):
    """Between-PSU variance of score totals, with full-frame n_h (domain logic)."""
    U = np.asarray(U)
    df = pd.DataFrame(U)
    df["psu"] = psu
    tot = df.groupby("psu").sum()                       # PSU totals for domain PSUs
    allpsu = frame.psu_stratum.index
    tot = tot.reindex(allpsu, fill_value=0.0)           # zero for out-of-domain PSUs
    strat = frame.psu_stratum.loc[tot.index].values
    k = U.shape[1]
    B = np.zeros((k, k))
    for h in np.unique(strat):
        Z = tot.values[strat == h]
        nh = Z.shape[0]
        if nh < 2:
            continue                                     # lonely PSU: contributes 0
        Zc = Z - Z.mean(axis=0)
        B += nh / (nh - 1) * Zc.T @ Zc
    return B


def _irls(X, y, w, family, offset=None, maxit=100, tol=1e-10):
    n, p = X.shape
    off = np.zeros(n) if offset is None else offset
    if family == "gaussian":
        beta = np.linalg.lstsq(X * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]
        return beta, True
    beta = np.zeros(p)
    if family == "binomial":
        beta[0] = np.log((np.average(y, weights=w) + 1e-6) / (1 - np.average(y, weights=w) + 1e-6)) if np.all(X[:, 0] == 1) else 0
    if family == "poisson":
        beta[0] = np.log(np.average(y, weights=w)) if np.all(X[:, 0] == 1) else 0
    conv = False
    for _ in range(maxit):
        eta = np.clip(X @ beta + off, -30, 30)
        if family == "binomial":
            mu = 1 / (1 + np.exp(-eta)); v = mu * (1 - mu)
        else:
            mu = np.exp(eta); v = mu
        z = eta - off + (y - mu) / np.maximum(v, 1e-12)
        W = w * v
        sw = np.sqrt(W)
        new = np.linalg.lstsq(X * sw[:, None], z * sw, rcond=None)[0]   # robust to near-singular cells
        if np.max(np.abs(new - beta)) < tol:
            beta = new; conv = True; break
        beta = new
    return beta, conv


def svyglm(data: pd.DataFrame, y: str, X: pd.DataFrame, frame: SurveyFrame,
           family="binomial", wcol="wt", psucol="v021"):
    """Design-based GLM on a domain. X must include an intercept column.

    Returns dict with coef (Series), vcov (DataFrame), df, fitted, converged.
    """
    Xm = X.values.astype(float)
    yy = data[y].values.astype(float)
    w = data[wcol].values.astype(float)
    beta, conv = _irls(Xm, yy, w, family)
    eta = Xm @ beta
    if family == "binomial":
        mu = 1 / (1 + np.exp(-eta)); v = mu * (1 - mu)
    elif family == "poisson":
        mu = np.exp(eta); v = mu
    else:
        mu = eta; v = np.ones_like(eta)
    A = (Xm.T * (w * v)) @ Xm
    U = Xm * (w * (yy - mu))[:, None]
    B = _score_variance(U, data[psucol].values, frame)
    Ainv = np.linalg.pinv(A)
    V = Ainv @ B @ Ainv
    n_psu = data[psucol].nunique()
    n_str = frame.psu_stratum.loc[data[psucol].unique()].nunique()
    df = (n_psu - n_str) + 1 - Xm.shape[1]
    cols = list(X.columns)
    return {"coef": pd.Series(beta, cols), "vcov": pd.DataFrame(V, cols, cols),
            "df": df, "fitted": mu, "converged": conv, "X": X, "family": family,
            "w": w, "design_df": n_psu - n_str}


def term(fit, name, exp=True, level=0.95):
    b = fit["coef"][name]; se = np.sqrt(fit["vcov"].loc[name, name])
    q = stats.t.ppf(0.5 + level / 2, fit["df"])
    p = 2 * stats.t.sf(abs(b / se), fit["df"])
    out = {"beta": b, "se": se, "p": p}
    if exp:
        out.update(ratio=np.exp(b), lo=np.exp(b - q * se), hi=np.exp(b + q * se))
    else:
        out.update(est=b, lo=b - q * se, hi=b + q * se)
    return out


def standardized_rd(fit, X: pd.DataFrame, exposure: str, delta=1.0, cols_shift=None):
    """Finite +delta shift in exposure; weighted mean change in fitted probability.
    Delta-method SE conditional on the standardisation distribution (as in R code)."""
    b = fit["coef"].values
    X0 = X.values.astype(float)
    X1 = X0.copy()
    j = list(X.columns).index(exposure)
    X1[:, j] = X1[:, j] + delta
    p0 = 1 / (1 + np.exp(-(X0 @ b))); p1 = 1 / (1 + np.exp(-(X1 @ b)))
    w = fit["w"] / fit["w"].sum()
    rd = np.sum(w * (p1 - p0))
    g = ((w * p1 * (1 - p1))[:, None] * X1 - (w * p0 * (1 - p0))[:, None] * X0).sum(0)
    se = np.sqrt(g @ fit["vcov"].values @ g)
    q = stats.t.ppf(0.975, fit["df"])
    return {"p0": 100 * np.sum(w * p0), "p1": 100 * np.sum(w * p1), "rd_pp": 100 * rd,
            "rd_lo": 100 * (rd - q * se), "rd_hi": 100 * (rd + q * se),
            "p_rd": 2 * stats.t.sf(abs(rd / se), fit["df"])}


def design_matrix(data: pd.DataFrame, numeric=(), categorical=(), intercept=True, drop_first=True):
    parts = []
    if intercept:
        parts.append(pd.DataFrame({"Intercept": np.ones(len(data))}, index=data.index))
    if numeric:
        parts.append(data[list(numeric)].astype(float))
    for c in categorical:
        d = pd.get_dummies(data[c].astype("category"), prefix=c, drop_first=drop_first, dtype=float)
        parts.append(d)
    X = pd.concat(parts, axis=1)
    X = X.loc[:, X.std() > 0].copy() if intercept else X
    if intercept and "Intercept" not in X:
        X.insert(0, "Intercept", 1.0)
    return X


def svymean(data, var, frame, wcol="wt", psucol="v021"):
    """Weighted mean (ratio estimator) with linearised design SE on a domain."""
    y = data[var].values.astype(float); w = data[wcol].values
    m = np.sum(w * y) / np.sum(w)
    U = (w * (y - m) / np.sum(w))[:, None]
    V = _score_variance(U, data[psucol].values, frame)[0, 0]
    se = np.sqrt(V)
    n_psu = data[psucol].nunique(); n_str = frame.psu_stratum.loc[data[psucol].unique()].nunique()
    q = stats.t.ppf(0.975, n_psu - n_str)
    return {"mean": m, "se": se, "lo": m - q * se, "hi": m + q * se}


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); prev = 1.0
    for i in range(n - 1, -1, -1):
        prev = min(prev, p[o[i]] * n / (i + 1)); q[o[i]] = prev
    return q


def fmt_ci(est, lo, hi, d=2):
    return f"{est:.{d}f} ({lo:.{d}f}, {hi:.{d}f})"


# ---------------------------------------------------------------- fixed-effects LPM (added for the manuscript)
def within_lpm(data, y, exposure, num, cat, frame: SurveyFrame, group="v021", also_absorb=None, wcol="wt"):
    """Weighted fixed-effects linear probability model with design-based (strata/PSU) sandwich variance.

    `group` fixed effects are absorbed by weighted within-transformation; `also_absorb` adds a second set
    (e.g. interviewer) by alternating projections. df = (#domain PSUs - #domain strata) - k.
    Returns the exposure coefficient on the outcome's scale (proportion) with 95% CI.
    """
    X = design_matrix(data, numeric=[exposure] + list(num), categorical=list(cat), intercept=False)
    w = data[wcol].values.astype(float)
    groups = [data[group].values] + ([data[also_absorb].values] if also_absorb else [])
    ws = pd.Series(w, index=data.index)

    def demean(M):
        M = pd.DataFrame(M, index=data.index)
        for _ in range(500 if also_absorb else 1):
            old = M.values.copy()
            for g in groups:
                mw = M.mul(w, axis=0).groupby(g).transform("sum").div(ws.groupby(g).transform("sum"), axis=0)
                M = M - mw
            if np.max(np.abs(M.values - old)) < 1e-10:
                break
        return M.values

    Xd = demean(X.values.astype(float)); yd = demean(data[[y]].values.astype(float))[:, 0]
    keep = Xd.std(0) > 1e-10; Xd = Xd[:, keep]; cols = list(np.array(X.columns)[keep])
    beta = np.linalg.lstsq(Xd * np.sqrt(w)[:, None], yd * np.sqrt(w), rcond=None)[0]
    e = yd - Xd @ beta
    Ainv = np.linalg.pinv((Xd.T * w) @ Xd)
    V = Ainv @ _score_variance(Xd * (w * e)[:, None], data["v021"].values, frame) @ Ainv
    df = data["v021"].nunique() - frame.psu_stratum.loc[data["v021"].unique()].nunique() - len(cols)
    j = cols.index(exposure); b, se = beta[j], np.sqrt(V[j, j]); q = stats.t.ppf(.975, df)
    return {"est": b, "se": se, "lo": b - q * se, "hi": b + q * se, "p": 2 * stats.t.sf(abs(b / se), df), "df": df}
