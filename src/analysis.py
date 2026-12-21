"""Statistics: Spearman correlations, BH-FDR, partial correlations, robustness.

All functions are deterministic (no resampling); leave-one-out uses an exact,
vectorised jackknife of Spearman's rho (verified against scipy in the tests).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

FIELLER_VAR = 1.06  # variance factor of Fisher-z for Spearman's rho (Fieller et al. 1957)

Pair = tuple[str, str]  # (diversity_metric, amr_column)


def _clean(*arrays: object) -> list[np.ndarray]:
    arrs = [np.asarray(a, dtype=float) for a in arrays]
    mask = np.logical_and.reduce([np.isfinite(a) for a in arrs])
    return [a[mask] for a in arrs]


def spearman_pair(x: object, y: object) -> tuple[float, float, int]:
    """Spearman rho, two-sided p and n (NaN if n < 4 or a variable is constant)."""
    x, y = _clean(x, y)
    n = len(x)
    if n < 4 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return float("nan"), float("nan"), n
    rho, p = stats.spearmanr(x, y)
    return float(rho), float(p), n


def spearman_ci(rho: float, n: int, level: float = 0.95) -> tuple[float, float]:
    """Approximate CI for Spearman's rho via Fisher z with Fieller variance."""
    if not np.isfinite(rho) or n < 5:
        return float("nan"), float("nan")
    z = np.arctanh(np.clip(rho, -0.999999, 0.999999))
    se = np.sqrt(FIELLER_VAR / (n - 3))
    zc = stats.norm.ppf(0.5 + level / 2)
    return float(np.tanh(z - zc * se)), float(np.tanh(z + zc * se))


def bh_adjust(p: object) -> np.ndarray:
    """Benjamini-Hochberg q-values (NaN p-values are ignored and stay NaN)."""
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    m = np.isfinite(p)
    if m.any():
        q[m] = multipletests(p[m], method="fdr_bh")[1]
    return q


def bh_critical_p(p: object, q: object, alpha: float) -> float:
    """Largest raw p-value declared significant by BH at ``alpha`` (NaN if none)."""
    p = np.asarray(p, float)
    q = np.asarray(q, float)
    sel = np.isfinite(q) & (q <= alpha)
    return float(p[sel].max()) if sel.any() else float("nan")


def _finish(out: pd.DataFrame, alpha: float) -> pd.DataFrame:
    out["q_value"] = bh_adjust(out["p_value"])
    out["significant"] = out["q_value"] <= alpha
    out["direction"] = np.select([out.rho > 0, out.rho < 0], ["positive", "negative"], "none")
    out["abs_rho"] = out.rho.abs()
    return out.sort_values(["q_value", "abs_rho"], ascending=[True, False]).reset_index(drop=True)


def correlation_table(df: pd.DataFrame, div_cols: list[str], amr_cols: list[str],
                      alpha: float = 0.05) -> pd.DataFrame:
    """Spearman rho / p / CI for every (diversity metric x AMR column) + BH-FDR."""
    rows = []
    for d in div_cols:
        for a in amr_cols:
            rho, p, n = spearman_pair(df[d], df[a])
            lo, hi = spearman_ci(rho, n)
            rows.append({"diversity_metric": d, "drug_class": a, "n": n, "rho": rho,
                         "ci_low": lo, "ci_high": hi, "p_value": p})
    return _finish(pd.DataFrame(rows), alpha)


def partial_spearman(x: object, y: object, z: object) -> tuple[float, float, int]:
    """Partial Spearman correlation of x and y controlling for z (rank residuals).

    p-value from a t distribution with n - 3 degrees of freedom.
    """
    x, y, z = _clean(x, y, z)
    n = len(x)
    if n < 5 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return float("nan"), float("nan"), n
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    Z = np.column_stack([np.ones(n), rz])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    r = float(np.corrcoef(ex, ey)[0, 1])
    dof = n - 3
    t = r * np.sqrt(dof / max(1e-300, 1 - r ** 2))
    return r, float(2 * stats.t.sf(abs(t), dof)), n


def partial_correlation_table(df: pd.DataFrame, div_cols: list[str], amr_cols: list[str],
                              covariate: str, alpha: float = 0.05) -> pd.DataFrame:
    """Partial Spearman for every pair, controlling for ``covariate`` + BH-FDR."""
    rows = []
    for d in div_cols:
        for a in amr_cols:
            rho, p, n = partial_spearman(df[d], df[a], df[covariate])
            rows.append({"diversity_metric": d, "drug_class": a, "covariate": covariate,
                         "n": n, "rho": rho, "p_value": p})
    return _finish(pd.DataFrame(rows), alpha)


def jackknife_spearman(x: object, y: object, block: int = 256) -> tuple[np.ndarray, np.ndarray]:
    """Exact leave-one-out Spearman rho and p for every left-out observation.

    Uses the identity that removing observation i lowers the (average) rank of
    every j with x_j > x_i by 1 and of every tied j (x_j == x_i) by 0.5, so the
    n leave-one-out correlations are computed without re-ranking.
    """
    x, y = _clean(x, y)
    n = len(x)
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    m = n - 1
    rho = np.empty(n)
    for s in range(0, n, block):
        idx = np.arange(s, min(s + block, n))
        ax = (x[None, :] > x[idx, None]) + 0.5 * (x[None, :] == x[idx, None])
        ay = (y[None, :] > y[idx, None]) + 0.5 * (y[None, :] == y[idx, None])
        nx = rx[None, :] - ax
        ny = ry[None, :] - ay
        nx[np.arange(len(idx)), idx] = 0.0
        ny[np.arange(len(idx)), idx] = 0.0
        sx, sy = nx.sum(1), ny.sum(1)
        cov = (nx * ny).sum(1) - sx * sy / m
        vx = (nx ** 2).sum(1) - sx ** 2 / m
        vy = (ny ** 2).sum(1) - sy ** 2 / m
        with np.errstate(invalid="ignore", divide="ignore"):
            rho[idx] = cov / np.sqrt(vx * vy)
    with np.errstate(invalid="ignore", divide="ignore"):
        t = rho * np.sqrt((m - 2) / (1 - rho ** 2))
    p = 2 * stats.t.sf(np.abs(t), m - 2)
    return rho, p


def leave_one_out_table(df: pd.DataFrame, pairs: list[Pair], crit_p: float,
                        id_col: str = "sample_key") -> pd.DataFrame:
    """Sample-level leave-one-out robustness for the given pairs.

    ``survives`` = no sign change in any LOO fit AND every LOO p-value <= the
    BH critical p-value of the full analysis.
    """
    rows = []
    for d, a in pairs:
        sub = df[[id_col, d, a]].dropna()
        rho_full, p_full, n = spearman_pair(sub[d], sub[a])
        r_i, p_i = jackknife_spearman(sub[d], sub[a])
        k = int(np.nanargmax(np.abs(r_i - rho_full)))
        flips = int((np.sign(r_i) != np.sign(rho_full)).sum())
        nonsig = int((p_i > crit_p).sum()) if np.isfinite(crit_p) else n
        rows.append({"diversity_metric": d, "drug_class": a, "n": n, "rho_full": rho_full,
                     "p_full": p_full, "rho_loo_min": np.nanmin(r_i),
                     "rho_loo_max": np.nanmax(r_i), "p_loo_max": np.nanmax(p_i),
                     "bh_critical_p": crit_p, "n_sign_flips": flips,
                     "n_loo_not_significant": nonsig,
                     "most_influential_sample": sub[id_col].iloc[k],
                     "survives": flips == 0 and nonsig == 0})
    return pd.DataFrame(rows)


def leave_one_study_out(df: pd.DataFrame, pairs: list[Pair], crit_p: float,
                        study_col: str = "study_name") -> tuple[pd.DataFrame, pd.DataFrame]:
    """Leave-one-study-out Spearman for the given pairs (detail + per-pair summary)."""
    rows = []
    for d, a in pairs:
        rho_full, _, _ = spearman_pair(df[d], df[a])
        for s in sorted(df[study_col].unique()):
            sub = df[df[study_col] != s]
            rho, p, n = spearman_pair(sub[d], sub[a])
            rows.append({"diversity_metric": d, "drug_class": a, "left_out_study": s,
                         "n_left_out": int((df[study_col] == s).sum()), "n": n, "rho": rho,
                         "p_value": p, "rho_full": rho_full})
    det = pd.DataFrame(rows)
    if det.empty:
        return det, det
    g = det.groupby(["diversity_metric", "drug_class"])
    summ = g.agg(rho_full=("rho_full", "first"), rho_min=("rho", "min"),
                 rho_max=("rho", "max"), p_max=("p_value", "max"),
                 n_studies=("left_out_study", "nunique")).reset_index()
    flips = (det.assign(f=np.sign(det.rho) != np.sign(det.rho_full))
             .groupby(["diversity_metric", "drug_class"]).f.sum()
             .rename("n_sign_flips").reset_index())
    summ = summ.merge(flips, on=["diversity_metric", "drug_class"])
    summ["bh_critical_p"] = crit_p
    summ["survives"] = (summ.n_sign_flips == 0) & (summ.p_max <= crit_p)
    return det, summ


def random_effects_meta(rhos: np.ndarray, ns: np.ndarray) -> dict[str, float]:
    """DerSimonian-Laird random-effects pooling of Spearman rhos (Fisher z scale)."""
    rhos = np.asarray(rhos, float)
    ns = np.asarray(ns, float)
    ok = np.isfinite(rhos) & (ns > 4)
    rhos, ns = rhos[ok], ns[ok]
    k = len(rhos)
    if k == 0:
        return {"k": 0, "rho_pooled": np.nan, "ci_low": np.nan, "ci_high": np.nan,
                "p_value": np.nan, "tau2": np.nan, "I2": np.nan}
    z = np.arctanh(np.clip(rhos, -0.999999, 0.999999))
    v = FIELLER_VAR / (ns - 3)
    w = 1 / v
    zf = (w * z).sum() / w.sum()
    Q = float((w * (z - zf) ** 2).sum())
    C = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (Q - (k - 1)) / C) if (k > 1 and C > 0) else 0.0
    ws = 1 / (v + tau2)
    zr = (ws * z).sum() / ws.sum()
    se = np.sqrt(1 / ws.sum())
    return {"k": k, "rho_pooled": float(np.tanh(zr)), "ci_low": float(np.tanh(zr - 1.96 * se)),
            "ci_high": float(np.tanh(zr + 1.96 * se)),
            "p_value": float(2 * stats.norm.sf(abs(zr / se))),
            "tau2": tau2, "I2": max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0}


def per_study_meta(df: pd.DataFrame, div_cols: list[str], amr_cols: list[str],
                   study_col: str = "study_name", min_n: int = 20,
                   alpha: float = 0.05) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Within-study Spearman per pair and random-effects meta-analysis (+ BH)."""
    studies = df[study_col].value_counts()
    studies = studies[studies >= min_n].index
    det, meta = [], []
    for d in div_cols:
        for a in amr_cols:
            rr, nn = [], []
            for s in studies:
                sub = df[df[study_col] == s]
                rho, p, n = spearman_pair(sub[d], sub[a])
                det.append({"diversity_metric": d, "drug_class": a, "study": s, "n": n,
                            "rho": rho, "p_value": p})
                rr.append(rho)
                nn.append(n)
            meta.append({"diversity_metric": d, "drug_class": a,
                         **random_effects_meta(np.array(rr), np.array(nn))})
    meta_df = pd.DataFrame(meta)
    meta_df["q_value"] = bh_adjust(meta_df.p_value)
    meta_df["significant"] = meta_df.q_value <= alpha
    return pd.DataFrame(det), meta_df.sort_values("p_value").reset_index(drop=True)


def median_split_table(df: pd.DataFrame, div_cols: list[str], amr_cols: list[str],
                       alpha: float = 0.05) -> pd.DataFrame:
    """Mann-Whitney U: AMR counts in high (> median) vs low (<= median) diversity.

    ``rank_biserial`` > 0 means higher counts in the high-diversity group.
    """
    rows = []
    for d in div_cols:
        sub = df[df[d].notna()]
        med = sub[d].median()
        hi = sub[d] > med
        for a in amr_cols:
            xh, xl = sub.loc[hi, a].to_numpy(float), sub.loc[~hi, a].to_numpy(float)
            if len(xh) == 0 or len(xl) == 0:
                continue
            u, p = stats.mannwhitneyu(xh, xl, alternative="two-sided")
            rows.append({"diversity_metric": d, "drug_class": a, "median_split_value": med,
                         "n_high": len(xh), "n_low": len(xl), "median_high": np.median(xh),
                         "median_low": np.median(xl), "mean_high": xh.mean(),
                         "mean_low": xl.mean(), "U": u, "p_value": p,
                         "rank_biserial": 2 * u / (len(xh) * len(xl)) - 1})
    out = pd.DataFrame(rows)
    out["q_value"] = bh_adjust(out.p_value)
    out["significant"] = out.q_value <= alpha
    return out


def subgroup_correlations(df: pd.DataFrame, div_cols: list[str], amr_cols: list[str],
                          group_col: str, alpha: float = 0.05) -> pd.DataFrame:
    """Correlation table within each level of ``group_col`` (BH within subgroup)."""
    parts = []
    for g, sub in df.groupby(group_col):
        t = correlation_table(sub, div_cols, amr_cols, alpha)
        t.insert(0, group_col, g)
        parts.append(t)
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def select_top_pairs(corr: pd.DataFrame, n: int, alpha: float,
                     exclude: tuple[str, ...] = ("ALL_ARGS",)) -> tuple[list[Pair], bool]:
    """Top-n pairs by |rho| among BH-significant ones (excluding totals).

    Returns (pairs, all_significant). If no pair is significant, the top-n by
    |rho| are returned with ``all_significant=False`` so plots are still made
    but clearly labelled as non-significant.
    """
    c = corr[~corr.drug_class.isin(exclude)].dropna(subset=["rho"])
    sig = c[c.q_value <= alpha].sort_values("abs_rho", ascending=False)
    if len(sig):
        top = sig.head(n)
        return list(zip(top.diversity_metric, top.drug_class)), True
    top = c.sort_values("abs_rho", ascending=False).head(n)
    return list(zip(top.diversity_metric, top.drug_class)), False
