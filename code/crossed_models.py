"""Linear mixed models with interviewers crossed with clusters, fitted by REML (used by notebook 24).

Interviewers and clusters never cross field teams, so the covariance matrix is block-diagonal by team and each team needs only a
small matrix (its clusters plus its interviewers). `Crossed` fits one variable; `CrossedPair` fits the score of all women and an
outcome of the sampled children jointly, with free covariances between interviewers, clusters and persons
(a two-variable extension of the hierarchical models for interviewer effects in Hox 1994).
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize, minimize_scalar, brentq

CHI = 3.841458820694124


def _onehot(codes, k):
    Z = np.zeros((len(codes), k)); Z[np.arange(len(codes)), codes] = 1; return Z


class Crossed:
    """y = X b + cluster + interviewer + error. `icc()` gives interviewer and cluster intraclass correlations with profile-likelihood intervals."""

    def __init__(self, y, X, cl, iv, team):
        self.n, self.p = X.shape; W = np.column_stack([X, y]); self.WW = W.T @ W; self.blocks = []
        for t in np.unique(team):
            ix = team == t; c, ci = np.unique(cl[ix], return_inverse=True); i, ii = np.unique(iv[ix], return_inverse=True)
            Z = np.column_stack([_onehot(ci, len(c)), _onehot(ii, len(i))]); self.blocks.append((len(c), len(i), Z.T @ Z, Z.T @ W[ix]))

    def dev(self, la, lu):
        """-2 restricted log likelihood (up to a constant) at the variance ratios la = var_cluster / var_e, lu = var_interviewer / var_e."""
        A = self.WW.copy(); ld = 0.0
        for kc, ki, ZZ, ZW in self.blocks:
            s = np.sqrt(np.r_[np.full(kc, la), np.full(ki, lu)]); M = s[:, None] * ZZ * s; M[np.diag_indices_from(M)] += 1
            L = cholesky(M, lower=True); ld += 2 * np.log(np.diag(L)).sum(); B = solve_triangular(L, s[:, None] * ZW, lower=True); A -= B.T @ B
        p = self.p; XX, Xy, yy = A[:p, :p], A[:p, p], A[p, p]; rss = yy - Xy @ np.linalg.solve(XX, Xy); self._s2 = rss / (self.n - p)
        return (self.n - p) * np.log(self._s2) + ld + np.linalg.slogdet(XX)[1]

    def fit(self):
        o = minimize(lambda t: self.dev(*np.exp(t)), [-1.5, -2.0], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-7, "maxiter": 2000})
        self.la, self.lu = np.exp(o.x); self.d0 = o.fun; self.dev(self.la, self.lu); self.s2 = self._s2; return self

    def icc(self):
        tot = 1 + self.la + self.lu; out = {}
        for name, val in (("interviewer", self.lu / tot), ("cluster", self.la / tot)):
            def prof(r):
                g = (lambda o: self.dev(o, r * (1 + o) / (1 - r))) if name == "interviewer" else (lambda o: self.dev(r * (1 + o) / (1 - r), o))
                return minimize_scalar(lambda t: g(np.exp(t)), bounds=(-12, 3), method="bounded", options={"xatol": 1e-6}).fun - self.d0 - CHI
            lo = 0.0 if prof(1e-7) < 0 else brentq(prof, 1e-7, val, xtol=1e-6); hi = brentq(prof, val, min(.95, val * 4 + .05), xtol=1e-6); out[name] = (val, lo, hi)
        return out


class CrossedPair:
    """Score z of all women (rows 0..n-1) and outcome y of the sampled children (rows `pos` of z), jointly."""

    def __init__(self, z, Xz, y, Xy, pos, cl, iv, team):
        self.qz, self.qy = Xz.shape[1], Xy.shape[1]; single = np.ones(len(z), bool); single[pos] = False; self.nB, self.nS = len(pos), int(single.sum())
        Wz = np.column_stack([Xz, z]); Wy = np.column_stack([Xy, y]); self.b = []; ypos = np.full(len(z), -1); ypos[pos] = np.arange(len(pos))
        for t in np.unique(team):
            ix = np.flatnonzero(team == t); c, ci = np.unique(cl[ix], return_inverse=True); i, ii = np.unique(iv[ix], return_inverse=True)
            Z = np.column_stack([_onehot(ci, len(c)), _onehot(ii, len(i))]); s = single[ix]; ZB, ZS = Z[~s], Z[s]; A = Wz[ix][~s]; C = Wz[ix][s]; Y = Wy[ypos[ix][~s]]
            self.b.append((len(c), len(i), ZB.T @ ZB, ZS.T @ ZS, ZB.T @ A, ZS.T @ C, ZB.T @ Y, A.T @ A, C.T @ C, A.T @ Y, Y.T @ Y))

    @staticmethod
    def cov(l11, l21, l22):
        a, d = np.exp(l11), np.exp(l22); return np.array([[a * a, a * l21], [a * l21, l21 * l21 + d * d]]), np.array([[a, 0], [l21, d]])

    def dev(self, th):
        E, _ = self.cov(*th[:3]); _, Lc = self.cov(*th[3:6]); _, Li = self.cov(*th[6:9]); P = np.linalg.inv(E); s = 1 / E[0, 0]; qz, qy = self.qz, self.qy
        q = qz + qy + 1; WW = np.zeros((q, q)); ld = 0.0
        def merge_cols(Mz, My):                                                        # columns [Xz, z] and [Xy, y] -> [Xz, Xy, z + y]
            return np.column_stack([Mz[:, :qz], My[:, :qy], Mz[:, qz] + My[:, qy]])
        for kc, ki, ZZB, ZZS, ZA, ZC, ZY, AA, CC, AY, YY in self.b:
            k = kc + ki; top = np.block([[P[0, 0] * ZZB + s * ZZS, P[0, 1] * ZZB], [P[0, 1] * ZZB, P[1, 1] * ZZB]])
            R = np.vstack([merge_cols(P[0, 0] * ZA + s * ZC, P[0, 1] * ZY), merge_cols(P[0, 1] * ZA, P[1, 1] * ZY)])
            g = lambda a, b: np.r_[np.full(kc, Lc[a, b]), np.full(ki, Li[a, b])]
            d11, d21, d22 = g(0, 0), g(1, 0), g(1, 1); H = np.zeros((2 * k, 2 * k)); j = np.arange(k); H[j, j] = d11; H[k + j, j] = d21; H[k + j, k + j] = d22
            M = H.T @ top @ H; M[np.diag_indices_from(M)] += 1; L = cholesky(M, lower=True); ld += 2 * np.log(np.diag(L)).sum(); B = solve_triangular(L, H.T @ R, lower=True)
            zz = P[0, 0] * AA + s * CC; zy = P[0, 1] * AY; yy = P[1, 1] * YY; full = np.block([[zz, zy], [zy.T, yy]]); full = merge_cols(full[:, :qz + 1], full[:, qz + 1:]); full = merge_cols(full.T[:, :qz + 1], full.T[:, qz + 1:]).T
            WW += full - B.T @ B
        p = qz + qy; XX, Xr, rr = WW[:p, :p], WW[:p, p], WW[p, p]
        return self.nB * np.linalg.slogdet(E)[1] + self.nS * np.log(E[0, 0]) + ld + np.linalg.slogdet(XX)[1] + rr - Xr @ np.linalg.solve(XX, Xr)

    def fit(self, start):
        o = minimize(self.dev, start, method="BFGS", options={"gtol": 1e-3, "maxiter": 300}); o2 = minimize(self.dev, o.x, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-5, "maxiter": 1500})
        self.th = o2.x if o2.fun <= o.fun else o.x; self.d0 = min(o.fun, o2.fun); return self

    def corr(self, part="interviewer"):
        S, _ = self.cov(*self.th[{"person": slice(0, 3), "cluster": slice(3, 6), "interviewer": slice(6, 9)}[part]]); return S[0, 1] / np.sqrt(S[0, 0] * S[1, 1]), S

    def profile_corr(self, r):
        """Deviance difference with the interviewer correlation fixed at r."""
        def f(t):                                       # t: 6 person and cluster parameters, log sd_u, log sd_v
            su, sv = np.exp(t[6]), np.exp(t[7]); return self.dev(np.r_[t[:6], t[6], r * sv, np.log(sv * np.sqrt(1 - r * r))])
        _, S = self.corr(); x0 = np.r_[self.th[:6], np.log(np.sqrt(S[0, 0])), np.log(np.sqrt(S[1, 1]))]
        return minimize(f, x0, method="BFGS", options={"gtol": 1e-3, "maxiter": 200}).fun - self.d0

    def corr_ci(self):
        r0, _ = self.corr(); f = lambda r: self.profile_corr(r) - CHI
        lo = brentq(f, -.985, r0, xtol=.002) if f(-.985) > 0 else -1.0; hi = brentq(f, r0, .985, xtol=.002) if f(.985) > 0 else 1.0; return r0, lo, hi


class CrossedLogit:
    """Logistic model with crossed random intercepts for clusters and interviewers, Laplace approximation (as R's glmer with nAGQ = 1).
    The intra-interviewer correlation is var_interviewer / (var_interviewer + var_cluster + 3.29), as in DHS Methodological Report 32."""

    def __init__(self, y, cl, iv, team):
        self.n = len(y); self.b = []
        for t in np.unique(team):
            ix = team == t; c, ci = np.unique(cl[ix], return_inverse=True); i, ii = np.unique(iv[ix], return_inverse=True)
            Z = np.column_stack([_onehot(ci, len(c)), _onehot(ii, len(i))]); self.b.append((len(c), len(i), Z, y[ix].astype(float), np.zeros(Z.shape[1])))
        p = y.mean(); self.start = np.r_[np.log(p / (1 - p)), -0.7, -0.7]

    def dev(self, th):
        b0, sc, si = th[0], np.exp(th[1]), np.exp(th[2]); tot = 0.0
        for h, (kc, ki, Z, y, u) in enumerate(self.b):
            L = np.r_[np.full(kc, sc), np.full(ki, si)]; ZL = Z * L; u = u.copy()
            for _ in range(50):
                eta = b0 + ZL @ u; mu = 1 / (1 + np.exp(-eta)); g = ZL.T @ (y - mu) - u; H = (ZL.T * (mu * (1 - mu))) @ ZL; H[np.diag_indices_from(H)] += 1; step = np.linalg.solve(H, g); u += step
                if np.abs(step).max() < 1e-8: break
            eta = b0 + ZL @ u; tot += -2 * (y * eta - np.logaddexp(0, eta)).sum() + u @ u + np.linalg.slogdet(H)[1]; self.b[h] = (kc, ki, Z, y, u)
        return tot

    def fit(self):
        o = minimize(self.dev, self.start, method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-3, "maxiter": 400}); vc, vi = np.exp(2 * o.x[1]), np.exp(2 * o.x[2]); tot = vc + vi + np.pi ** 2 / 3
        return {"var_cluster": vc, "var_interviewer": vi, "iic": vi / tot, "icc_cluster": vc / tot, "converged": o.success}
