"""Figures: correlation heatmaps, scatter plots, median-split boxplots, robustness."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from statsmodels.nonparametric.smoothers_lowess import lowess  # noqa: E402

sns.set_theme(style="whitegrid", context="paper")


def stars(q: float) -> str:
    """Significance stars for a BH q-value."""
    if q is None or not np.isfinite(q):
        return ""
    return "***" if q <= 0.001 else "**" if q <= 0.01 else "*" if q <= 0.05 else ""


def _order_rows(piv: pd.DataFrame) -> list[str]:
    rows = [r for r in piv.mean(axis=1).sort_values().index if r != "ALL_ARGS"]
    return rows + (["ALL_ARGS"] if "ALL_ARGS" in piv.index else [])


def plot_correlation_heatmap(corr: pd.DataFrame, out_path: Path, title: str,
                             value_col: str = "rho", q_col: str = "q_value") -> None:
    """Heatmap of rho (drug classes x diversity metrics) with BH significance stars."""
    piv = corr.pivot(index="drug_class", columns="diversity_metric", values=value_col)
    qp = corr.pivot(index="drug_class", columns="diversity_metric", values=q_col)
    order = _order_rows(piv)
    piv, qp = piv.loc[order], qp.loc[order, piv.columns]
    annot = np.empty(piv.shape, dtype=object)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = piv.iat[i, j]
            annot[i, j] = "" if not np.isfinite(v) else f"{v:.2f}{stars(qp.iat[i, j])}"
    arr = piv.to_numpy(dtype=float)
    vmax = float(np.nanmax(np.abs(arr))) if np.isfinite(arr).any() else 0.1
    vmax = max(vmax, 0.05)
    fig, ax = plt.subplots(figsize=(1.5 * piv.shape[1] + 3.5, 0.42 * piv.shape[0] + 2))
    sns.heatmap(piv, annot=annot, fmt="", cmap="RdBu_r", center=0, vmin=-vmax, vmax=vmax,
                linewidths=0.5, cbar_kws={"label": "Spearman rho"}, ax=ax)
    ax.set_xlabel("alpha-diversity metric")
    ax.set_ylabel("drug class (distinct AMR genes)")
    ax.set_title(title + "\n* q<=0.05, ** q<=0.01, *** q<=0.001 (BH)")
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def plot_top_pair_scatters(df: pd.DataFrame, pairs: list[tuple[str, str]], corr: pd.DataFrame,
                           out_dir: Path, random_state: int, significant: bool) -> list[Path]:
    """Scatter (jittered counts) + OLS line + LOWESS for each pair, with rho/p/q."""
    rng = np.random.default_rng(random_state)
    paths: list[Path] = []
    n = len(pairs)
    if n == 0:
        return paths
    fig_all, axes = plt.subplots(1, n, figsize=(4.2 * n, 4), squeeze=False)
    for k, (d, a) in enumerate(pairs):
        sub = df[[d, a]].dropna()
        x = sub[d].to_numpy(float)
        y = sub[a].to_numpy(float)
        yj = y + rng.uniform(-0.25, 0.25, len(y))
        row = corr[(corr.diversity_metric == d) & (corr.drug_class == a)].iloc[0]
        label = (f"rho = {row.rho:.3f}\np = {row.p_value:.2e}\n"
                 f"q(BH) = {row.q_value:.2e}\nn = {int(row.n)}")
        slope, intercept = np.polyfit(x, y, 1)
        xs = np.linspace(x.min(), x.max(), 100)
        lw = lowess(y, x, frac=0.3, it=0, delta=0.01 * np.ptp(x), return_sorted=True)
        fig, ax = plt.subplots(figsize=(5, 4.2))
        for target in (ax, axes[0, k]):
            target.scatter(x, yj, s=5, alpha=0.2, edgecolor="none", color="steelblue")
            target.plot(xs, intercept + slope * xs, color="crimson", lw=2, label="OLS fit")
            target.plot(lw[:, 0], lw[:, 1], color="black", lw=1.2, ls="--", label="LOWESS")
            target.text(0.02, 0.98, label, transform=target.transAxes, va="top", fontsize=8,
                        bbox=dict(boxstyle="round", fc="white", alpha=0.85))
            target.set_xlabel(d)
            target.set_ylabel(f"distinct {a} genes (jittered)")
        ax.legend(loc="upper right", fontsize=7)
        ax.set_title(("" if significant else "[NOT significant] ") + f"{a} vs {d}")
        fig.tight_layout()
        p = out_dir / f"scatter_{k + 1}_{a}_vs_{d}.png"
        fig.savefig(p, dpi=200)
        plt.close(fig)
        paths.append(p)
    fig_all.tight_layout()
    fig_all.savefig(out_dir / "scatter_top_pairs_panel.png", dpi=200)
    plt.close(fig_all)
    return paths


def plot_median_split_boxplots(df: pd.DataFrame, div_cols: list[str], amr_cols: list[str],
                               tests: pd.DataFrame, out_dir: Path) -> list[Path]:
    """Boxplots of per-class AMR counts in low vs high (median split) diversity."""
    paths: list[Path] = []
    for d in div_cols:
        sub = df[df[d].notna()]
        grp = np.where(sub[d] > sub[d].median(), "high", "low")
        long = sub[amr_cols].assign(group=grp).melt(id_vars="group", var_name="drug_class",
                                                    value_name="n_genes")
        fig, ax = plt.subplots(figsize=(0.75 * len(amr_cols) + 3, 4.8))
        sns.boxplot(data=long, x="drug_class", y="n_genes", hue="group",
                    hue_order=["low", "high"], order=amr_cols, showfliers=False, ax=ax,
                    palette={"low": "#e08214", "high": "#542788"})
        ax.set_yscale("symlog", linthresh=1)
        ymax = long.groupby("drug_class").n_genes.quantile(0.98).reindex(amr_cols).to_numpy()
        t = tests[tests.diversity_metric == d].set_index("drug_class")
        for i, a in enumerate(amr_cols):
            if a in t.index:
                ax.text(i, max(ymax[i], 1) * 1.3, stars(t.loc[a, "q_value"]),
                        ha="center", fontsize=9)
        ax.set_title(f"Distinct AMR genes per class: low vs high {d}\n"
                     "(median split; Mann-Whitney U, BH stars)")
        ax.set_xlabel("")
        ax.set_ylabel("distinct AMR genes (symlog)")
        plt.setp(ax.get_xticklabels(), rotation=40, ha="right")
        fig.tight_layout()
        p = out_dir / f"boxplot_median_split_{d}.png"
        fig.savefig(p, dpi=200)
        plt.close(fig)
        paths.append(p)
    return paths


def plot_loso(loso: pd.DataFrame, out_path: Path) -> None:
    """Leave-one-study-out rho for each top pair (points) vs full-data rho (red line)."""
    if loso.empty:
        return
    loso = loso.assign(pair=loso.drug_class + " ~ " + loso.diversity_metric)
    pairs = loso.pair.unique()
    fig, ax = plt.subplots(figsize=(7, 0.6 * len(pairs) + 1.5))
    for i, pr in enumerate(pairs):
        s = loso[loso.pair == pr]
        ax.scatter(s.rho, np.full(len(s), i), s=12, alpha=0.6, color="steelblue")
        ax.plot([s.rho_full.iloc[0]] * 2, [i - 0.35, i + 0.35], color="crimson", lw=2)
    ax.axvline(0, color="grey", lw=0.8)
    ax.set_yticks(range(len(pairs)))
    ax.set_yticklabels(pairs)
    ax.set_xlabel("Spearman rho with one study removed (red = all studies)")
    ax.set_title("Leave-one-study-out robustness")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def plot_forest(per_study: pd.DataFrame, meta: pd.DataFrame, pair: tuple[str, str],
                out_path: Path) -> None:
    """Forest plot of within-study rho and the random-effects pooled estimate."""
    d, a = pair
    s = per_study[(per_study.diversity_metric == d) &
                  (per_study.drug_class == a)].dropna(subset=["rho"])
    m = meta[(meta.diversity_metric == d) & (meta.drug_class == a)]
    if s.empty or m.empty:
        return
    s = s.sort_values("rho")
    se = np.sqrt(1.06 / (s.n - 3))
    z = np.arctanh(np.clip(s.rho, -0.999, 0.999))
    lo, hi = np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)
    fig, ax = plt.subplots(figsize=(6.5, 0.22 * len(s) + 1.8))
    y = np.arange(len(s))
    ax.errorbar(s.rho, y, xerr=[s.rho - lo, hi - s.rho], fmt="o", ms=3,
                color="steelblue", lw=0.8)
    mm = m.iloc[0]
    ax.errorbar([mm.rho_pooled], [-1.5],
                xerr=[[mm.rho_pooled - mm.ci_low], [mm.ci_high - mm.rho_pooled]],
                fmt="D", color="crimson", ms=6)
    ax.axvline(0, color="grey", lw=0.8)
    ax.set_yticks(list(y) + [-1.5])
    ax.set_yticklabels([f"{st} (n={n})" for st, n in zip(s.study, s.n)] +
                       ["Random-effects pooled"], fontsize=6)
    ax.set_xlabel("Spearman rho (95% CI)")
    ax.set_title(f"{a} ~ {d}: pooled rho={mm.rho_pooled:.3f}, I2={mm.I2:.2f}, k={int(mm.k)}")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
