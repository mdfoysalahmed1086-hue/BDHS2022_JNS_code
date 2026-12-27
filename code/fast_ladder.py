"""Fast bootstrap of the design ladder (notebook 22 onwards).

`revision_utils.Ladder` refits every rung for every replicate. Bootstrap multipliers are constant within clusters, so
each rung depends on the replicate only through sums over clusters of fixed cross-products. `FastLadder` stores those
cross-products once and gets thousands of replicates from matrix products. Interviewers never cross field teams, so
interviewer effects are removed team by team. Notebook 22 checks that the results equal those of `Ladder` (notebook 17).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bdhs_utils import design_matrix
from revision_utils import NUM, CAT


def _cross(X, w, g, G):
    """Sum of w x x' within each group g (0..G-1), flattened: G x p^2."""
    p = X.shape[1]; out = np.zeros((G, p * p)); wx = X * w[:, None]
    order = np.argsort(g, kind="stable"); gs = g[order]; cut = np.flatnonzero(np.diff(gs)) + 1
    for ix in np.split(order, cut):
        out[g[ix[0]]] = (wx[ix].T @ X[ix]).ravel()
    return out


def _demean(M, w, g, G):
    s = np.bincount(g, w, G); s[s == 0] = 1
    mu = np.stack([np.bincount(g, w * M[:, k], G) for k in range(M.shape[1])], 1) / s[:, None]
    return M - mu[g]


def _solve_first(A, k):
    """Coefficient of column 0 from B stacked cross-product matrices A (B x q x q); columns 0..k-1 are regressors, the last is y."""
    XX = A[:, :k, :k].copy(); Xy = A[:, :k, -1]
    d = np.einsum("bii->bi", XX); ref = d.max(1, keepdims=True); dead = d < 1e-13 * ref
    b, i = np.nonzero(dead)
    XX[b, i, :] = 0; XX[b, :, i] = 0; XX[b, i, i] = 1; Xy = np.where(dead, 0, Xy)
    sc = 1 / np.sqrt(np.einsum("bii->bi", XX)); XX = XX * sc[:, :, None] * sc[:, None, :]
    i = np.arange(k); XX[:, i, i] += 1e-12
    out = np.linalg.solve(XX, (Xy * sc)[:, :, None])[:, 0, 0] * sc[:, 0]
    out[dead[:, 0]] = np.nan
    return out


class FastLadder:
    """One indicator-score pair. `estimates(M)` takes multipliers (B x number of clusters of the frame) and returns a dict of rungs."""

    def __init__(self, data, y, z, cluster_pos, team_of_interviewer, proxy=None, num=NUM, cat=CAT, cluster="v021", interviewer="interviewer"):
        w = data["wt"].values.astype(float); yv = data[y].values.astype(float)
        cl = pd.Series(cluster_pos).loc[data[cluster].values].values.astype(int)
        self.used, g = np.unique(cl, return_inverse=True); G = len(self.used); self.G = G
        X1 = design_matrix(data, numeric=[z] + list(num), categorical=list(cat))
        cols = [z] + [c for c in X1.columns if c != z]
        self.p1 = len(cols); self.C1 = _cross(np.column_stack([X1[cols].values.astype(float), yv]), w, g, G)
        Xf = design_matrix(data, numeric=[z] + list(num), categorical=list(cat), intercept=False); assert Xf.columns[0] == z
        P = np.zeros((len(data), 0))
        if proxy is not None:
            pr = pd.get_dummies(pd.Series(np.asarray(proxy)).astype("category"), drop_first=True, dtype=float); P = pr.values
        self.px, self.pp = Xf.shape[1], P.shape[1]
        M = _demean(np.column_stack([Xf.values.astype(float), P, yv]), w, g, G); self.q = M.shape[1]
        self.C2 = _cross(M, w, g, G)
        iv = data[interviewer].values; tm = pd.Series(team_of_interviewer).loc[iv].values
        self.teams = []
        for t in np.unique(tm):
            r = np.flatnonzero(tm == t); ivs, j = np.unique(iv[r], return_inverse=True); cu, gg = np.unique(g[r], return_inverse=True); k = len(ivs)
            D = np.zeros((len(r), k)); D[np.arange(len(r)), j] = 1; D = _demean(D, w[r], gg, len(cu))
            DD = np.zeros((len(cu), k * k)); DX = np.zeros((len(cu), k * self.q)); wD = D * w[r][:, None]
            for c in range(len(cu)):
                ix = gg == c; DD[c] = (wD[ix].T @ D[ix]).ravel(); DX[c] = (wD[ix].T @ M[r[ix]]).ravel()
            self.teams.append((cu, k, DD, DX))

    def estimates(self, mult, chunk=2000):
        mult = np.atleast_2d(mult)[:, self.used]; out = {}
        for s in range(0, len(mult), chunk):
            m = mult[s:s + chunk]; B = len(m); q = self.q; res = {}
            A1 = (m @ self.C1).reshape(B, self.p1 + 1, self.p1 + 1); res["r1"] = _solve_first(A1, self.p1)
            A = (m @ self.C2).reshape(B, q, q); keep3 = np.r_[np.arange(self.px), q - 1]
            res["r2"] = _solve_first(A[:, keep3][:, :, keep3], self.px)
            R = A.copy()
            for cu, k, DD, DX in self.teams:
                S = (m[:, cu] @ DD).reshape(B, k, k); V = (m[:, cu] @ DX).reshape(B, k, q)
                tr = np.einsum("bii->b", S); tr = np.where(tr > 0, tr, 1.0)
                S = S + (tr * 1e-10)[:, None, None] * np.eye(k)
                R -= np.einsum("bki,bkj->bij", V, np.linalg.solve(S, V))
            res["r3"] = _solve_first(R[:, keep3][:, :, keep3], self.px)
            if self.pp: res["r4"] = _solve_first(R, self.px + self.pp)
            for r, v in res.items(): out.setdefault(r, []).append(v)
        return {r: np.concatenate(v) for r, v in out.items()}


def raowu_matrix(raowu, B, rng):
    """B draws of Rao-Wu multipliers over all clusters of the frame (rows), in the same order as `RaoWu.draw`."""
    return np.stack([raowu.draw(rng) for _ in range(B)])


def team_matrix(cluster_team, B, rng):
    """B draws that resample whole field teams: G - 1 of G teams with replacement, multiplier G / (G - 1) per draw."""
    G = int(cluster_team.max()) + 1; out = np.zeros((B, G))
    for b in range(B): np.add.at(out[b], rng.choice(G, size=G - 1, replace=True), G / (G - 1))
    return out[:, cluster_team]


def change_table(obs, draws, pairs=(("r2", "r1"), ("r3", "r2"), ("r4", "r3"))):
    """Observed changes, percentile 95% intervals, two-sided bootstrap p values and their Monte Carlo standard errors."""
    rows = []
    for a, b in pairs:
        if a not in obs: continue
        d = draws[a] - draws[b]; d = d[np.isfinite(d)]; t = min((d <= 0).mean(), (d >= 0).mean())
        rows.append({"contrast": f"{a} - {b}", "est_pp": 100 * (obs[a] - obs[b]), "se_pp": 100 * d.std(ddof=1), "lo_pp": 100 * np.quantile(d, .025), "hi_pp": 100 * np.quantile(d, .975),
                     "p": min(1.0, max(2 * t, 1 / len(d))), "p_mcse": 2 * np.sqrt(max(t, 1 / len(d)) * (1 - t) / len(d)), "draws": len(d)})
    return rows
