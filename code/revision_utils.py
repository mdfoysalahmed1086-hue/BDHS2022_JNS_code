"""Helpers for the revision notebooks (16-20).

* `setup_samples()` builds the analysis samples exactly as notebooks 08 and 10 do.
* `Ladder` holds one indicator-score pair and estimates the four rungs of the design ladder quickly
  (weighted fixed effects absorbed with sparse matrices). Its point estimates equal those of
  `bdhs_utils.within_lpm` and of the pooled survey-weighted linear model; notebook 17 checks this.
* `raowu_multipliers()` draws Rao-Wu bootstrap multipliers over the full survey frame (16 strata, 674 PSUs),
  resampling n_h - 1 PSUs with replacement in each stratum (Rao and Wu 1988), as in notebooks 10 and 12.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp

from bdhs_utils import OUT_DIR, SurveyFrame, design_matrix

NUM = ["v012", "maternal_age_sq", "v730", "v136", "v137", "media_index", "b19", "bord"]
CAT = ["v106", "v130", "v701", "v190", "b4", "twin"]
PRIMARY = ["v012", "maternal_age_sq", "v106", "v130", "v701", "v730", "v190", "v136", "v137", "media_index",
           "b4", "b19", "bord", "twin"]

# recall items outside the eight MDD food groups (notebook 08) and the outcome-specific original proxies
NON_MDD = ["v409", "v410", "v410a", "v412c", "v413", "v413c", "v413d", "v414r", "v414s", "v414t"]
PROXY_ORIGINAL = {c: NON_MDD for c in ["mdd_5of8", "mmf", "mad", "eff", "zvf"]}
PROXY_ORIGINAL["swb"] = ["v409", "v412c", "v414r", "v414s", "v414t"]
PROXY_ORIGINAL["ufc"] = ["v409", "v410", "v410a", "v412c", "v413", "v413c", "v413d", "v414s"]

INDICATORS = [("ebf", "Exclusive breastfeeding", "0-5"), ("mixmf", "Mixed milk feeding", "0-5"),
              ("cbf", "Continued breastfeeding", "12-23"), ("mdd_5of8", "Minimum dietary diversity", "6-23"),
              ("mmf", "Minimum meal frequency", "6-23"), ("mad", "Minimum acceptable diet", "6-23"),
              ("eff", "Egg and/or flesh food", "6-23"), ("swb", "Sweet beverage", "6-23"),
              ("ufc", "Unhealthy food", "6-23"), ("zvf", "Zero vegetable or fruit", "6-23"),
              ("bof", "Bottle feeding", "0-23")]
LABEL = {c: l for c, l, _ in INDICATORS}
SAMPLE = {c: s for c, _, s in INDICATORS}
SCORE = {"phq5": "PHQ-9", "gad5": "GAD-7"}


def setup_samples(check=True):
    """Read the analysis file and build the four analysis samples (as in notebooks 08 and 10)."""
    d = pd.read_parquet(OUT_DIR / "analysis_children.parquet")
    frame = SurveyFrame(d.v021, d.v022, d.wt)
    d["phq5"] = d.phq9_score / 5
    d["gad5"] = d.gad7_score / 5
    d["interviewer"] = d.v028
    complete = d[["phq9_score", "gad7_score"] + PRIMARY].notna().all(axis=1) & (d.v701 != 8) & (d.alive == 1)
    yl = d.m39a.notna()
    S = {"6-23": d[complete & yl & d.b19.between(6, 23)].copy(), "0-5": d[complete & yl & (d.b19 <= 5)].copy(),
         "12-23": d[complete & yl & d.b19.between(12, 23)].copy(), "0-23": d[complete & yl & (d.b19 <= 23)].copy()}
    if check:
        n = {k: len(v) for k, v in S.items()}
        assert n == {"6-23": 2516, "0-5": 899, "12-23": 1554, "0-23": 3415}, n
    return d, frame, S


# ---------------------------------------------------------------- weighted fixed-effects absorption
def _codes(x):
    return pd.factorize(np.asarray(x))[0]


def _indicator(codes):
    n = len(codes)
    return sp.csr_matrix((np.ones(n), (np.arange(n), codes)), shape=(n, int(codes.max()) + 1))


def absorb(M, w, groups, tol=1e-10, maxit=500):
    """Subtract weighted group means of every column of M; with two or more group sets, alternate
    until the largest change is below `tol` (as bdhs_utils.within_lpm does)."""
    M = np.array(M, dtype=float, copy=True)
    D = [_indicator(_codes(g)) for g in groups]
    S = [np.asarray(Di.T @ w).ravel() for Di in D]
    for _ in range(maxit if len(groups) > 1 else 1):
        old = M.copy() if len(groups) > 1 else None
        for Di, s in zip(D, S):
            M = M - Di @ ((Di.T @ (M * w[:, None])) / s[:, None])
        if old is not None and np.max(np.abs(M - old)) < tol:
            break
    return M


def wls_coef(X, y, w, j):
    sw = np.sqrt(w)
    return np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0][j]


class Ladder:
    """Point estimates on the four rungs for one indicator and one score (proportion per unit of z).

    rung 1  pooled: survey-weighted linear model with intercept and the primary covariates
    rung 2  cluster (PSU) fixed effects
    rung 3  cluster and interviewer fixed effects
    rung 4  rung 3 plus the proxy, entered as categories (only if `proxy` is given)
    """

    def __init__(self, data, y, z, proxy=None, num=NUM, cat=CAT, cluster="v021", interviewer="interviewer"):
        self.y = data[y].values.astype(float)
        self.w = data["wt"].values.astype(float)
        self.psu = data["v021"].values
        self.g_cl = data[cluster].values
        self.g_iv = data[interviewer].values
        Xp = design_matrix(data, numeric=[z] + list(num), categorical=list(cat))
        self.Xp, self.jp = Xp.values.astype(float), list(Xp.columns).index(z)
        Xf = design_matrix(data, numeric=[z] + list(num), categorical=list(cat), intercept=False)
        self.Xf, self.jf = Xf.values.astype(float), list(Xf.columns).index(z)
        self.X4 = None
        if proxy is not None:
            dd = data[[z] + list(num) + list(cat)].copy()
            dd["proxy__"] = np.asarray(proxy)
            X4 = design_matrix(dd, numeric=[z] + list(num), categorical=list(cat) + ["proxy__"], intercept=False)
            self.X4, self.j4 = X4.values.astype(float), list(X4.columns).index(z)

    def _fe(self, X, j, w, keep, groups):
        M = absorb(np.column_stack([self.y[keep], X[keep]]), w, [g[keep] for g in groups])
        yd, Xd = M[:, 0], M[:, 1:]
        cols = Xd.std(0) > 1e-10
        if not cols[j]:
            return np.nan
        return wls_coef(Xd[:, cols], yd, w, int(cols[:j].sum()))

    def estimates(self, mult=None):
        """Rung estimates; `mult` = bootstrap multiplier per record (None = observed sample)."""
        if mult is None:
            keep = np.ones(len(self.y), bool); w = self.w
        else:
            keep = mult > 0; w = self.w[keep] * mult[keep]
        out = {"r1": wls_coef(self.Xp[keep], self.y[keep], w, self.jp),
               "r2": self._fe(self.Xf, self.jf, w, keep, [self.g_cl]),
               "r3": self._fe(self.Xf, self.jf, w, keep, [self.g_cl, self.g_iv])}
        if self.X4 is not None:
            out["r4"] = self._fe(self.X4, self.j4, w, keep, [self.g_cl, self.g_iv])
        return out


# ---------------------------------------------------------------- Rao-Wu bootstrap over the full frame
class RaoWu:
    def __init__(self, frame: SurveyFrame):
        ps = frame.psu_stratum
        self.psus = ps.index.values
        self.strata = {h: np.where(ps.values == h)[0] for h in np.unique(ps.values)}
        self.pos = pd.Series(np.arange(len(self.psus)), index=self.psus)

    def draw(self, rng):
        mult = np.zeros(len(self.psus))
        for h, idx in self.strata.items():
            nh = len(idx)
            if nh < 2:
                mult[idx] = 1.0
                continue
            np.add.at(mult, rng.choice(idx, size=nh - 1, replace=True), nh / (nh - 1))
        return mult

    def record_multipliers(self, mult, psu):
        return mult[self.pos.loc[np.asarray(psu)].values]


def summarize_draws(obs, draws, pairs=(("r2", "r1"), ("r3", "r2"), ("r4", "r3"), ("r3", "r1"), ("r4", "r1"))):
    """Observed differences between rungs with bootstrap SE, percentile 95% interval and two-sided p."""
    rows = []
    for a, b in pairs:
        if a not in obs or b not in obs:
            continue
        diff = draws[a] - draws[b]
        diff = diff[np.isfinite(diff)]
        est = obs[a] - obs[b]
        p = 2 * min((diff <= 0).mean(), (diff >= 0).mean())
        rows.append({"contrast": f"{a} - {b}", "est_pp": 100 * est, "boot_se_pp": 100 * diff.std(ddof=1),
                     "lo_pp": 100 * np.quantile(diff, .025), "hi_pp": 100 * np.quantile(diff, .975),
                     "p_boot": min(1.0, max(p, 1 / len(diff))), "draws": len(diff)})
    return rows
