"""Helpers for the interviewer checks (notebooks 22-24): women, teams, interviewers' shifts, and the test with other women."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pyreadstat
from scipy import stats
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from bdhs_utils import DATA_DIR, design_matrix, _score_variance
from revision_utils import CAT, INDICATORS, NUM, PROXY_ORIGINAL, absorb, setup_samples

COL = {"phq5": "phq9", "gad5": "gad7"}
WEBB = np.array([-np.sqrt(1.5), -1, -np.sqrt(.5), np.sqrt(.5), 1, np.sqrt(1.5)])


class Field:
    """Women with both scores, the interviewers, clusters and field teams, and the four child samples."""

    def __init__(self):
        self.d, self.frame, self.S = setup_samples(); mth = [f"mth{i}" for i in range(1, 17)]
        use = ["v001", "v002", "v003", "v005", "v006", "v012", "v016", "v028", "v106", "v130", "v136", "v150", "v190", "v201", "v213", "v438", "v445", "v803", "sqtype", "mth23"] + mth
        ir, _ = pyreadstat.read_dta(str(DATA_DIR / "BDIR81FL.DTA"), usecols=use, apply_value_formats=False)
        it = ir[mth].where(ir[mth].isin([0, 1, 2, 3])); ir["phq9"] = it[mth[7:]].sum(axis=1, min_count=9).astype(float); ir["gad7"] = it[mth[:7]].sum(axis=1, min_count=7).astype(float)
        w = ir[ir.sqtype == 1].dropna(subset=["phq9", "gad7"]).sort_values(["v001", "v002", "v003"]).reset_index(drop=True); w["wt"] = w.v005 / 1e6
        uc, ci = np.unique(w.v001.values, return_inverse=True); self.IV, ii = np.unique(w.v028.values, return_inverse=True); self.n_iv = len(self.IV)
        self.n_team, lab = connected_components(coo_matrix((np.ones(len(w)), (ci, ii + len(uc))), shape=(len(uc) + self.n_iv,) * 2), directed=False)
        self.team_cl = pd.Series(lab[:len(uc)], index=uc); self.teamof = lab[len(uc):]; self.team_iv = pd.Series(self.teamof, index=self.IV); self.dfb = self.n_iv - self.n_team
        w["team"] = self.team_cl.loc[w.v001].values; r = w.groupby("v001").v002.rank(method="dense"); w["pos"] = (r - 1) / (r.groupby(w.v001).transform("max") - 1).clip(lower=1)      # place in the listing order, 0 to 1
        key = lambda t: list(zip(t.v001.astype(int), t.v002.astype(int), t.v003.astype(int))); w["key"] = key(w); self.d["key"] = key(self.d); self.w = w
        kids = set(self.d.key[self.d.m39a.notna() & (self.d.b19 <= 23)]) | set().union(*[set(self.d.loc[self.S[k].index, "key"]) for k in self.S])
        self.other = w[~w.key.isin(kids)].copy(); homes = {k[:2] for k in kids}; self.elsewhere = self.other[[k[:2] not in homes for k in self.other.key]]
        self.T, self.reliability, self.loo, self.th = {}, {}, {}, {}
        for z, col in COL.items():
            P = self._parts(self.other, col); A, b = sum(v[0] for v in P.values()), sum(v[1] for v in P.values()); self.T[z] = self._solve(A, b); self.reliability[z] = self._reliability(col, z)
            self.loo[z] = {c: self._solve(A - P[c][0], b - P[c][1]) if c in P else self.T[z] for c in uc}
            H = self._parts(self.elsewhere, col); self.th[z] = self._solve(sum(v[0] for v in H.values()), sum(v[1] for v in H.values()))
        place = w.drop_duplicates(["v001", "v002"]).set_index(["v001", "v002"]).pos
        for t in list(self.S.values()):
            self.attach(t); t["pos"] = [place[(c, h)] for c, h in zip(t.v001.astype(int), t.v002.astype(int))]; t["pos2"] = t.pos ** 2

    def attach(self, t, cluster="v001", interviewer="v028"):
        """Add the interviewer's shifts (T_: all other women; Tc_: other clusters only; Th_: other households only) and the team."""
        i = np.searchsorted(self.IV, t[interviewer].values); t["team"] = self.teamof[i]
        for z in COL:
            t["T_" + z] = self.T[z][i]; t["Th_" + z] = self.th[z][i]; t["Tc_" + z] = [self.loo[z][c][k] for c, k in zip(t[cluster].values, i)]
        return t

    def _center(self, g):
        g = g.copy()
        for t in range(self.n_team): g[self.teamof == t] -= g[self.teamof == t].mean()
        return g

    def _parts(self, ow, col):
        cl = ow.v001.values; one = np.ones(len(ow)); y = absorb((ow[col].values / 5)[:, None], one, [cl])[:, 0]
        D = np.zeros((len(ow), self.n_iv)); D[np.arange(len(ow)), np.searchsorted(self.IV, ow.v028.values)] = 1; D = absorb(D, one, [cl])
        return {c: (D[ix].T @ D[ix], D[ix].T @ y[ix]) for c, ix in pd.Series(np.arange(len(ow))).groupby(cl).indices.items()}

    def _solve(self, A, b): return self._center(np.linalg.pinv(A, rcond=1e-10) @ b)

    def _reliability(self, col, z):
        ow = self.other; one = np.ones(len(ow)); cl = ow.v001.values; y = absorb((ow[col].values / 5)[:, None], one, [cl])[:, 0]; D = np.zeros((len(ow), self.n_iv)); D[np.arange(len(ow)), np.searchsorted(self.IV, ow.v028.values)] = 1; D = absorb(D, one, [cl])
        Ai = np.linalg.pinv(D.T @ D, rcond=1e-10); e = y - D @ (Ai @ (D.T @ y)); s2 = (e ** 2).sum() / (len(y) - len(np.unique(cl)) - self.dfb); vb = (self.T[z] ** 2).sum() / self.dfb
        self.shift_var = getattr(self, "shift_var", {}); self.shift_var[z] = s2 * Ai; return {"sd_points": 5 * np.sqrt(vb), "reliability": 1 - np.trace(s2 * Ai) / self.dfb / vb, "min_points": 5 * self.T[z].min(), "max_points": 5 * self.T[z].max()}

    def permutations(self, n, rng, keep=None):
        """n random reassignments of interviewers' shifts within field teams."""
        P = np.tile(np.arange(self.n_iv), (n, 1)); ok = np.ones(self.n_iv, bool) if keep is None else keep
        for t in range(self.n_team):
            ix = np.where((self.teamof == t) & ok)[0]; P[:, ix] = ix[np.argsort(rng.random((n, len(ix))), 1)]
        return P


# ---------------------------------------------------------------- the check with other women
def within(dd, y, x, num=NUM, cat=CAT, cluster="v021"):
    """Outcome and regressors (x first) after cluster fixed effects; survey weights; team labels."""
    X = design_matrix(dd, numeric=[x] + list(num), categorical=list(cat), intercept=False); w = dd.wt.values.astype(float)
    M = absorb(np.column_stack([dd[y].values.astype(float), X.values.astype(float)]), w, [dd[cluster].values]); yd, Xd = M[:, 0], M[:, 1:]; keep = Xd.std(0) > 1e-10
    return yd, Xd[:, keep], w, dd.team.values


def clustered(yd, Xd, w, g):
    A = np.linalg.pinv((Xd.T * w) @ Xd); b = A @ (Xd.T @ (w * yd)); e = yd - Xd @ b; U = pd.DataFrame(Xd * (w * e)[:, None]).groupby(g).sum().values; G = len(U)
    return b[0], np.sqrt((A @ (U.T @ U) @ A)[0, 0] * G / (G - 1)), G


def slope(a, scale=100):
    """Slope with a 95% interval and p value from team-clustered standard errors, t with G - 1 degrees of freedom."""
    b, se, G = clustered(*a); q = stats.t.ppf(.975, G - 1); return {"slope": scale * b, "lo": scale * (b - q * se), "hi": scale * (b + q * se), "p": 2 * stats.t.sf(abs(b / se), G - 1)}


def wild_p(a, B=9999, seed=5, h0=0.0):
    """Wild cluster bootstrap-t over teams with the null imposed and Webb weights (Cameron, Gelbach and Miller 2008)."""
    yd, Xd, w, g = a; gi = pd.factorize(g)[0]; G = gi.max() + 1; b, se, _ = clustered(*a); t0 = (b - h0) / se; y0 = yd - h0 * Xd[:, 0]; R = Xd[:, 1:]
    e0 = y0 - R @ (np.linalg.pinv((R.T * w) @ R) @ (R.T @ (w * y0))); A = np.linalg.pinv((Xd.T * w) @ Xd)
    H = np.stack([(Xd[gi == k].T * w[gi == k]) @ e0[gi == k] for k in range(G)]); XX = np.stack([(Xd[gi == k].T * w[gi == k]) @ Xd[gi == k] for k in range(G)])
    V = WEBB[np.random.default_rng(seed).integers(0, 6, (B, G))]; bb = (V @ H) @ A.T; s = (V[:, :, None] * H[None] - np.einsum("kij,bj->bki", XX, bb)) @ A[0]
    return (1 + (np.abs(bb[:, 0] / np.sqrt((s ** 2).sum(1) * G / (G - 1))) >= abs(t0)).sum()) / (1 + B)


def quad(F, dd, y, num=NUM, cat=CAT, cluster="v021"):
    """a and B such that the slope on any interviewer-level shift t is t'a / t'Bt."""
    X = design_matrix(dd, numeric=list(num), categorical=list(cat), intercept=False).values.astype(float); w = dd.wt.values.astype(float); D = np.zeros((len(dd), F.n_iv)); D[np.arange(len(dd)), np.searchsorted(F.IV, dd.v028.values)] = 1
    M = absorb(np.column_stack([dd[y].values.astype(float), D, X]), w, [dd[cluster].values]) * np.sqrt(w)[:, None]; k = F.n_iv; y_, D_, X_ = M[:, :1], M[:, 1:1 + k], M[:, 1 + k:]; Q = np.linalg.qr(X_[:, X_.std(0) > 1e-10])[0]
    y_ = y_ - Q @ (Q.T @ y_); D_ = D_ - Q @ (Q.T @ D_); return (D_.T @ y_)[:, 0], D_.T @ D_


def permutation_test(t, a, B, P, interval=True):
    """Slope, permutation p value, and the 95% interval of slopes that the test does not reject."""
    TP = t[P]; n1 = TP @ a; n2 = TP @ (B @ t); de = np.einsum("ij,jk,ik->i", TP, B, TP); b = (t @ a) / (t @ B @ t); p = lambda h: (1 + (np.abs(n1 - h * n2) / de >= abs(b - h) - 1e-12).sum()) / (1 + len(P)); s0 = np.std(n1 / de); ends = []
    if interval:
        for s in (-1, 1):
            x0, x1 = b, b + s * 6 * s0
            while p(x1) > .05: x1 += s * 4 * s0
            for _ in range(40):
                m = (x0 + x1) / 2; x0, x1 = (m, x1) if p(m) > .05 else (x0, m)
            ends.append(x0)
    return b, p(0.0), ends


def next_door(dd, y, x):
    """Differences between consecutive sampled children of a cluster in listing order (removes anything smooth across the cluster)."""
    o = dd.sort_values(["v001", "v002"]); X = design_matrix(o, numeric=[x] + list(NUM), categorical=list(CAT), intercept=False).values.astype(float); c = o.v001.values; k = c[1:] == c[:-1]
    D = np.diff(X, axis=0)[k]; return np.diff(o[y].values.astype(float))[k], D[:, D.std(0) > 1e-10], np.sqrt(o.wt.values[1:] * o.wt.values[:-1])[k], o.team.values[1:][k]


def iv_share(y, cl, iv):
    """Share of the within-cluster variance explained by interviewer fixed effects (unweighted)."""
    one = np.ones(len(y)); y = np.asarray(y, float)[:, None]; rc = absorb(y, one, [cl])[:, 0]; ri = absorb(y, one, [cl, iv], tol=1e-10, maxit=1000)[:, 0]; return 1 - (ri ** 2).sum() / (rc ** 2).sum()


def swap_blocks(cl, iv, rng):
    """Permute interviewers' identities within each cluster: every interviewer's set of households stays together."""
    out = iv.copy()
    for ix in pd.Series(np.arange(len(cl))).groupby(cl).indices.values():
        u, j = np.unique(iv[ix], return_inverse=True); out[ix] = u[rng.permutation(len(u))][j]
    return out


# ---------------------------------------------------------------- closed-form tests of the changes between rungs
def influence(dd, y, z, proxy=None):
    """Slope on z on each rung and its influence values (one per case): the change between two rungs is a difference of these."""
    w = dd.wt.values.astype(float); yv = dd[y].values.astype(float); X1 = design_matrix(dd, numeric=[z] + list(NUM), categorical=list(CAT)); X1 = X1[[z] + [c for c in X1.columns if c != z]].values.astype(float)
    Xf = design_matrix(dd, numeric=[z] + list(NUM), categorical=list(CAT), intercept=False).values.astype(float); R = {"r1": (X1, []), "r2": (Xf, ["v021"]), "r3": (Xf, ["v021", "interviewer"])}
    if proxy is not None: R["r4"] = (np.column_stack([Xf, pd.get_dummies(pd.Series(proxy).astype("category"), drop_first=True, dtype=float).values]), ["v021", "interviewer"])
    out = {}
    for r, (M, groups) in R.items():
        A = np.column_stack([yv, M])
        if groups: A = absorb(A, w, [dd[g].values for g in groups], tol=1e-11, maxit=2000)
        yd, Xd = A[:, 0], A[:, 1:]
        if groups: Xd = Xd[:, Xd.std(0) > 1e-9]
        Ai = np.linalg.pinv((Xd.T * w) @ Xd); b = Ai @ (Xd.T @ (w * yd)); out[r] = (b[0], (Xd @ Ai[0]) * w * (yd - Xd @ b))
    return out


def change_tests(dd, I, frame, pairs=(("r2", "r1", "community"), ("r3", "r2", "interviewer"), ("r4", "r3", "proxy"))):
    """Changes with standard errors from influence values summed over sampled clusters within strata, over teams, and over clusters and interviewers (two-way)."""
    tm, iv, cl = (pd.factorize(dd[c].values)[0] for c in ("team", "interviewer", "v021")); cell = pd.factorize(cl * 10000 + iv)[0]; n_cl = dd.v021.nunique(); df = n_cl - frame.psu_stratum.loc[dd.v021.unique()].nunique(); rows = []
    ss = lambda u, g: (lambda t: (t ** 2).sum() * len(t) / (len(t) - 1))(np.bincount(g, u))
    for a, b, name in pairs:
        if a not in I: continue
        est, u = I[a][0] - I[b][0], I[a][1] - I[b][1]; s1 = np.sqrt(_score_variance(u[:, None], dd.v021.values, frame)[0, 0]); s2 = np.sqrt(ss(u, tm)); G = tm.max() + 1; s3 = np.sqrt(ss(u, cl) + ss(u, iv) - ss(u, cell)); q1, q2 = stats.t.ppf(.975, df), stats.t.ppf(.975, G - 1)
        rows.append({"step": name, "est_pp": 100 * est, "se_pp": 100 * s1, "lo_pp": 100 * (est - q1 * s1), "hi_pp": 100 * (est + q1 * s1), "p": 2 * stats.t.sf(abs(est / s1), df),
                     "team_se_pp": 100 * s2, "team_lo_pp": 100 * (est - q2 * s2), "team_hi_pp": 100 * (est + q2 * s2), "team_p": 2 * stats.t.sf(abs(est / s2), G - 1), "twoway_se_pp": 100 * s3})
    return rows
