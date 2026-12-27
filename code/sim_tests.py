"""Size and power of the bootstrap tests of the changes between rungs (used by notebook 25).

Data as in notebook 11 (clusters visited by one of 20 teams, a random interviewer of the team for every case), optionally with
other sample sizes, interviewer shares and co-shifts. Each data set is tested with two bootstraps: clusters resampled
(J - 1 of J with replacement) and whole teams resampled (19 of 20). A change is "rejected" when its 95% percentile interval
excludes zero. All replicates of a data set come from sums over clusters of fixed cross-products, team by team.
"""
from __future__ import annotations

import json
import numpy as np
from bdhs_utils import DATA_DIR

cal = json.load(open(DATA_DIR / "simulation_calibration.json"))
SIZES = np.repeat(np.array(list(map(int, cal["cluster_size_counts"].keys()))), np.array(list(cal["cluster_size_counts"].values())))
TEAMS, IPT = cal["teams"], cal["interviewers_per_team"]; K = TEAMS * IPT
TOT = cal["phq_sd"] ** 2; VAR_A = 0.10 * TOT; VAR_WITHIN = TOT - VAR_A; SHARE = cal["interviewer_share_within_cluster"]; P0 = cal["mdd_prevalence"]


def simulate(rng, sizes=SIZES, share=SHARE, beta=0.0, rho_c=0.0, g_c=0.0, rho_v=0.0, g_v=0.0, lam_r=0.0, g_r=0.0, rel_proxy=0.5, outcomes=1, first_only=False, p0=P0, keep=None):
    """One survey. With several outcomes, artifacts and effects apply to all of them, or only to the first `first_only`."""
    J = len(sizes); team = rng.permutation(np.resize(np.arange(TEAMS), J)); cl = np.repeat(np.arange(J), sizes); n = len(cl)
    iv = team[cl] * IPT + rng.integers(0, IPT, n); var_u = share * VAR_WITHIN
    a = rng.normal(0, np.sqrt(VAR_A), J); u = rng.normal(0, np.sqrt(var_u), K); r = rng.normal(0, 1, n)
    S = 3.0 + a[cl] + rng.normal(0, np.sqrt(VAR_WITHIN - var_u - lam_r ** 2), n); z = (S + u[iv] + lam_r * r) / 5
    if keep is not None: keep["u"] = u
    on = np.zeros(outcomes); on[:int(first_only) if first_only else outcomes] = 1; Y = np.empty((n, outcomes))
    for k in range(outcomes):
        c = rho_c * a / np.sqrt(VAR_A) + np.sqrt(1 - rho_c ** 2) * rng.normal(0, 1, J); v = rho_v * u / np.sqrt(var_u) + np.sqrt(1 - rho_v ** 2) * rng.normal(0, 1, K)
        p = p0 + on[k] * (beta * (S - 3.0) / 5 + g_r * r) - (on[k] * g_c * c[cl]) - on[k] * g_v * v[iv]
        Y[:, k] = rng.random(n) < np.clip(p, 0.01, 0.99)
    proxy = np.sqrt(rel_proxy) * r + np.sqrt(1 - rel_proxy) * rng.normal(0, 1, n)
    return cl, iv, team, z, Y, proxy


def _bysum(g, G, M):
    return np.stack([np.bincount(g, M[:, k], G) for k in range(M.shape[1])], 1)


class Survey:
    """Cluster-level cross-products of one simulated survey; `rungs(mult)` returns B x outcomes arrays for rungs 1-4."""

    def __init__(self, cl, iv, team, z, Y, proxy):
        J = len(team); n_c = np.bincount(cl, minlength=J).astype(float); self.m = Y.shape[1]; m = self.m
        X = np.column_stack([z, proxy, Y]); one = np.ones(len(z)); tot = _bysum(cl, J, X); Xd = X - (tot / n_c[:, None])[cl]
        self.L1 = np.column_stack([n_c, tot[:, 0], tot[:, 2:], _bysum(cl, J, X[:, :1] * X[:, [0] + list(range(2, 2 + m))])])   # n, z, y.., zz, zy..
        cp = np.column_stack([Xd[:, :1] * Xd, Xd[:, 1:2] * Xd[:, 1:]]); self.C2 = _bysum(cl, J, cp)                              # zz zp zy.. | pp py..
        j = iv % IPT; D = np.zeros((len(z), IPT)); D[np.arange(len(z)), j] = 1; nd = _bysum(cl, J, D); Dd = D - (nd / n_c[:, None])[cl]
        DD = np.stack([np.bincount(cl, Dd[:, a] * Dd[:, b], J) for a in range(IPT) for b in range(IPT)], 1)
        DX = np.stack([np.bincount(cl, Dd[:, a] * Xd[:, b], J) for a in range(IPT) for b in range(2 + m)], 1)
        order = np.argsort(team, kind="stable"); size = np.bincount(team, minlength=TEAMS); w = size.max(); self.idx = np.full((TEAMS, w), J)
        s = 0
        for t in range(TEAMS): self.idx[t, :size[t]] = order[s:s + size[t]]; s += size[t]
        pad = np.vstack([np.column_stack([DD, DX]), np.zeros(IPT * IPT + IPT * (2 + m))]); self.T = pad[self.idx]; self.team = team; self.J = J

    def rungs(self, mult):
        B = len(mult); m = self.m; A = mult @ self.L1; n, sz, sy, zz, zy = A[:, 0], A[:, 1], A[:, 2:2 + m], A[:, 2 + m], A[:, 3 + m:]
        r1 = (zy - sz[:, None] * sy / n[:, None]) / (zz - sz ** 2 / n)[:, None]
        C = mult @ self.C2; r2 = C[:, 2:2 + m] / C[:, :1]
        Mt = np.column_stack([mult, np.zeros(B)])[:, self.idx]                                             # B x teams x clusters
        Q = np.einsum("btc,tcq->btq", Mt, self.T, optimize=True); S = Q[:, :, :IPT * IPT].reshape(B, TEAMS, IPT, IPT); V = Q[:, :, IPT * IPT:].reshape(B, TEAMS, IPT, 2 + m)
        tr = np.einsum("btii->bt", S); S = S + (np.where(tr > 0, tr, 1) * 1e-9)[:, :, None, None] * np.eye(IPT); W = np.linalg.solve(S, V)
        R = np.einsum("btia,btic->bac", V[:, :, :, :2], W, optimize=True)                                   # 2 x (2 + m) reductions
        z_z, z_p, z_y = C[:, 0] - R[:, 0, 0], C[:, 1] - R[:, 0, 1], C[:, 2:2 + m] - R[:, 0, 2:]; p_p, p_y = C[:, 2 + m] - R[:, 1, 1], C[:, 3 + m:] - R[:, 1, 2:]
        r3 = z_y / z_z[:, None]; det = z_z * p_p - z_p ** 2; r4 = (z_y * p_p[:, None] - p_y * z_p[:, None]) / det[:, None]
        return r1, r2, r3, r4


def draws(J, B, rng):
    out = np.zeros((B, J))
    for b in range(B): out[b] = np.bincount(rng.integers(0, J, J - 1), minlength=J) * J / (J - 1)
    return out


def pvalues(obs, boot):
    """Two-sided percentile bootstrap p values of the changes 2-1, 3-2, 4-3 (3 x outcomes) and of rung 1."""
    d = [boot[k + 1] - boot[k] for k in range(3)]; f = lambda x: np.maximum(2 * np.minimum((x <= 0).mean(0), (x >= 0).mean(0)), 1 / len(x))
    return np.stack([f(x) for x in d]), f(boot[0])


def experiment(R, B, seed, sizes=SIZES, sets=25, **kw):
    """R surveys, B replicates for each of the two schemes. Returns estimates (R x 4 x outcomes) and p values (R x 2 schemes x 4 x outcomes; the 4th is rung 1)."""
    rng = np.random.default_rng(seed); J = len(sizes); pool_c = [draws(J, B, rng) for _ in range(sets)]; pool_t = [draws(TEAMS, B, rng) for _ in range(sets)]
    m = kw.get("outcomes", 1); E = np.empty((R, 4, m)); P = np.empty((R, 2, 4, m)); one = np.ones((1, J))
    for r in range(R):
        s = Survey(*simulate(rng, sizes=sizes, **kw)); E[r] = np.concatenate(s.rungs(one));
        for k, M in enumerate((pool_c[r % sets], pool_t[r % sets][:, s.team])):
            pc, p1 = pvalues(E[r], s.rungs(M)); P[r, k, :3] = pc; P[r, k, 3] = p1
    return E, P


# ---------------------------------------------------------------- closed-form tests and the check with other respondents
def _within(cl, iv, team, X):
    """Cluster-demeaned columns, the same after removing interviewer effects, and each team's interviewer cross-products."""
    J = len(team); n_c = np.bincount(cl, minlength=J).astype(float); X2 = X - (_bysum(cl, J, X) / n_c[:, None])[cl]; j = iv % IPT; t = team[cl]
    D = np.zeros((len(cl), IPT)); D[np.arange(len(cl)), j] = 1; D = D - (_bysum(cl, J, D) / n_c[:, None])[cl]
    S = np.stack([np.bincount(t, D[:, a] * D[:, b], TEAMS) for a in range(IPT) for b in range(IPT)], 1).reshape(TEAMS, IPT, IPT)
    V = np.stack([np.bincount(t, D[:, a] * X2[:, b], TEAMS) for a in range(IPT) for b in range(X.shape[1])], 1).reshape(TEAMS, IPT, -1)
    g = np.linalg.solve(S + 1e-9 * np.trace(S, axis1=1, axis2=2)[:, None, None] * np.eye(IPT), V); return X2, X2 - np.einsum("ia,iab->ib", D, g[t]), D, S, t


def closed_form(cl, iv, team, z, Y, proxy):
    """Changes between rungs and their p values from the difference of influence values: (3 x outcomes), (2 x 3 x outcomes: clusters, teams)."""
    from scipy import stats
    J, m = len(team), Y.shape[1]; X2, X3, D, S, t = _within(cl, iv, team, np.column_stack([z, proxy, Y])); z0 = z - z.mean(); infl, est = [], []
    r4 = X3[:, 0] - X3[:, 1] * (X3[:, 0] @ X3[:, 1]) / (X3[:, 1] @ X3[:, 1])                              # score, net of the proxy
    for r, YY in ((z0, Y - Y.mean(0)), (X2[:, 0], X2[:, 2:]), (X3[:, 0], X3[:, 2:]), (r4, X3[:, 2:] - X3[:, 1:2] * (X3[:, 1] @ X3[:, 2:]) / (X3[:, 1] @ X3[:, 1]))):
        b = r @ YY / (r @ r); est.append(b); infl.append(r[:, None] * (YY - r[:, None] * b) / (r @ r))
    d = np.stack([est[k + 1] - est[k] for k in range(3)]); P = np.empty((2, 3, m))
    for h, (g, G) in enumerate(((cl, J), (t, TEAMS))):
        for k in range(3):
            u = _bysum(g, G, infl[k + 1] - infl[k]); se = np.sqrt((u ** 2).sum(0) * G / (G - 1)); P[h, k] = 2 * stats.t.sf(np.abs(d[k] / se), G - 1)
    return np.stack(est), d, P


def check_other(cl, iv, team, Y, shift, perm):
    """Slope of the outcome on an interviewer-level shift measured in other respondents, with a within-team permutation p value."""
    X2, _, D, S, t = _within(cl, iv, team, Y); a = np.stack([np.bincount(iv, X2[:, k], K) for k in range(Y.shape[1])], 1).reshape(TEAMS, IPT, -1); s = shift.reshape(TEAMS, IPT)
    f = lambda q: np.einsum("bta,tak->bk", q, a) / np.einsum("bta,tac,btc->b", q, S, q, optimize=True)[:, None]
    est = f(s[None])[0]; null = f(np.take_along_axis(np.broadcast_to(s, (len(perm), TEAMS, IPT)), perm, axis=2)); return est, (1 + (np.abs(null) >= np.abs(est)).sum(0)) / (1 + len(perm))


def experiment2(R, seed, NP=999, reliability=0.96, **kw):
    """R surveys tested in closed form and with the check. Returns rung estimates, changes' p values and the check's estimate and p value."""
    rng = np.random.default_rng(seed); m = kw.get("outcomes", 1); perm = rng.permuted(np.broadcast_to(np.arange(IPT), (NP, TEAMS, IPT)).copy(), axis=2); E = np.empty((R, 4, m)); P = np.empty((R, 2, 3, m)); C = np.empty((R, 2, m))
    for r in range(R):
        box = {}; s = simulate(rng, keep=box, **kw); E[r], _, P[r] = closed_form(*s); u = box["u"]; T = u / 5 + rng.normal(0, 1, K) * np.sqrt(u.var() * (1 / reliability - 1)) / 5
        C[r] = check_other(s[0], s[1], s[2], s[4], T, perm)
    return E, P, C
