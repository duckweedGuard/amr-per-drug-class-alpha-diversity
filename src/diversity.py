"""Alpha-diversity: formulas, precomputed values, rRNA processing and validation.

Formulas (natural log; p_i = n_i / N over taxa with n_i > 0):
* observed richness   S_obs = #{i : n_i > 0}
* Shannon             H = -sum p_i ln p_i
* Gini-Simpson        1 - sum p_i^2                       (plug-in)
* Gini-Simpson (unb.) 1 - sum n_i(n_i-1) / (N(N-1))       (Simpson 1949, unbiased)
* Chao1 (bias-corr.)  S_obs + F1(F1-1) / (2(F2+1))        (Chao 1987; Chiu et al. 2014)

KMA read counts in the Martiny resource are fractional (multi-mapping reads are
split). For Chao1, counts are converted to integers with ``max(1, round(n))``
for every n > 0 so that every observed taxon is retained; this is a documented
approximation (singletons/doubletons are defined on the rounded counts).
"""
from __future__ import annotations

from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

RRNA_USECOLS = ["run_accession", "kma_version", "phylum_name", "phylum_tax",
                "genus_name", "genus_tax", "fragmentCountAln"]


def _positive(counts: Iterable[float]) -> np.ndarray:
    if isinstance(counts, (np.ndarray, pd.Series)):
        c = np.asarray(counts, dtype=float)
    else:
        c = np.asarray(list(counts), dtype=float)
    return c[np.isfinite(c) & (c > 0)]


def observed_richness(counts: Iterable[float]) -> int:
    """Number of taxa with a positive count."""
    return int(_positive(counts).size)


def shannon(counts: Iterable[float]) -> float:
    """Shannon entropy (natural log) of a count vector; NaN if empty."""
    c = _positive(counts)
    if c.size == 0:
        return float("nan")
    p = c / c.sum()
    return float(-(p * np.log(p)).sum())


def gini_simpson(counts: Iterable[float]) -> float:
    """Plug-in Gini-Simpson index 1 - sum p^2; NaN if empty."""
    c = _positive(counts)
    if c.size == 0:
        return float("nan")
    p = c / c.sum()
    return float(1.0 - (p ** 2).sum())


def gini_simpson_unbiased(counts: Iterable[float]) -> float:
    """Unbiased Gini-Simpson 1 - sum n(n-1)/(N(N-1)); NaN if N <= 1."""
    c = _positive(counts)
    n = c.sum()
    if n <= 1:
        return float("nan")
    return float(1.0 - (c * (c - 1)).sum() / (n * (n - 1)))


def integerize_counts(counts: Iterable[float]) -> np.ndarray:
    """Convert fractional counts to integers: max(1, round(n)) for n > 0."""
    c = _positive(counts)
    return np.maximum(1, np.rint(c)).astype(int)


def chao1(counts: Iterable[float]) -> float:
    """Bias-corrected Chao1 richness on integerised counts; NaN if empty."""
    c = integerize_counts(counts)
    if c.size == 0:
        return float("nan")
    f1 = int((c == 1).sum())
    f2 = int((c == 2).sum())
    return float(c.size + f1 * (f1 - 1) / (2.0 * (f2 + 1)))


def alpha_metrics(counts: Iterable[float]) -> dict[str, float]:
    """All alpha-diversity metrics for one count vector."""
    c = _positive(counts)
    return {"richness": observed_richness(c), "shannon": shannon(c),
            "gini_simpson": gini_simpson(c), "gini_simpson_unbiased": gini_simpson_unbiased(c),
            "chao1": chao1(c), "total_count": float(c.sum())}


def alpha_diversity_table(long_df: pd.DataFrame, sample_col: str, taxon_col: str,
                          count_col: str) -> pd.DataFrame:
    """Compute alpha metrics per sample from a long (sample, taxon, count) table."""
    agg = long_df.groupby([sample_col, taxon_col], sort=False)[count_col].sum()
    rows = {s: alpha_metrics(v.to_numpy()) for s, v in agg.groupby(level=0, sort=False)}
    out = pd.DataFrame.from_dict(rows, orient="index")
    out.index.name = sample_col
    return out


def _kma_key(v: str) -> tuple[int, ...]:
    return tuple(int(p) if p.isdigit() else 0 for p in str(v).split("."))


def load_precomputed_diversity(path: Path) -> pd.DataFrame:
    """Read Martiny ``diversity.tsv`` and return one row per run (wide format).

    If a run was mapped with several KMA versions, the highest version that has
    a Genera row is kept (Genera, Phyla and ARG values from the same version).
    Columns: kma_version, total_fragments, {genus,phylum,arg}_{richness,shannon,
    gini_simpson,fragments}. ``*_gini_simpson`` is the resource's 'Simpson' column.
    """
    d = pd.read_csv(path, sep="\t",
                    dtype={"run_accession": str, "kma_version": str, "category": str})
    d["_k"] = d.kma_version.map(_kma_key)
    gen = (d[d.category == "Genera"].sort_values(["run_accession", "_k"])
           .drop_duplicates("run_accession", keep="last")[["run_accession", "kma_version"]])
    d = d.merge(gen, on=["run_accession", "kma_version"])
    out = gen.set_index("run_accession")
    out["total_fragments"] = d.groupby("run_accession").total_fragments.first()
    for cat, pre in (("Genera", "genus"), ("Phyla", "phylum"), ("ARG", "arg")):
        sub = d[d.category == cat].set_index("run_accession")
        out[f"{pre}_richness"] = sub["n"]
        out[f"{pre}_shannon"] = sub["Shannon"]
        out[f"{pre}_gini_simpson"] = sub["Simpson"]
        out[f"{pre}_fragments"] = sub["category_fragments"]
    return out


def filter_rrna_to_runs(raw_path: Path, runs: Iterable[str], out_path: Path,
                        chunksize: int = 2_000_000) -> tuple[pd.DataFrame, dict]:
    """Stream the 6.4 GB ``rRNA.tsv`` and keep only rows of ``runs``.

    Note (found during inspection): for a minority of runs the resource lists
    the same genus several times (different SILVA lineage strings) with an
    identical count; the precomputed ``diversity.tsv`` treats those rows as
    separate taxa. Here they are collapsed by summing per ``genus_tax`` (see
    :func:`alpha_diversity_table`), i.e. true genus-level diversity. The number
    of affected runs is reported. Result is cached to ``out_path`` (gzip TSV).
    """
    runs = set(runs)
    kept: list[pd.DataFrame] = []
    scanned = 0
    reader = pd.read_csv(raw_path, sep="\t", usecols=RRNA_USECOLS, dtype=str,
                         chunksize=chunksize)
    for i, chunk in enumerate(reader):
        scanned += len(chunk)
        sub = chunk[chunk.run_accession.isin(runs)]
        if len(sub):
            kept.append(sub)
        if i % 10 == 0:
            print(f"  rRNA.tsv: scanned {scanned:,} rows, kept {sum(map(len, kept)):,}")
    df = pd.concat(kept, ignore_index=True) if kept else pd.DataFrame(columns=RRNA_USECOLS)
    df["fragmentCountAln"] = pd.to_numeric(df["fragmentCountAln"], errors="coerce")
    dup = df.duplicated(["run_accession", "kma_version", "genus_tax"], keep=False)
    stats = {"rows_scanned": scanned, "rows_kept": int(len(df)),
             "runs_found": int(df.run_accession.nunique()),
             "runs_with_repeated_genus_rows": int(df.loc[dup, "run_accession"].nunique())}
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, sep="\t", index=False, compression="gzip")
    return df, stats


def manual_diversity_from_rrna(rrna: pd.DataFrame, kma_by_run: pd.Series) -> pd.DataFrame:
    """Genus- and phylum-level alpha metrics per run from filtered rRNA counts.

    Uses, for each run, the KMA version selected in the precomputed table
    (``kma_by_run``) so that manual and resource values are comparable.
    """
    r = rrna.merge(kma_by_run.rename("kma_sel"), left_on="run_accession", right_index=True)
    r = r[r.kma_version == r.kma_sel]
    gen = alpha_diversity_table(r, "run_accession", "genus_tax",
                                "fragmentCountAln").add_prefix("genus_")
    phy = alpha_diversity_table(r, "run_accession", "phylum_tax",
                                "fragmentCountAln").add_prefix("phylum_")
    return gen.join(phy, how="outer")


def validate_against_precomputed(manual: pd.DataFrame, pre: pd.DataFrame) -> pd.DataFrame:
    """Compare manual alpha metrics with the resource's precomputed values.

    The resource 'Simpson' column is compared with both the plug-in and the
    unbiased Gini-Simpson estimator.
    """
    rows = []
    pairs = []
    for lvl in ("genus", "phylum"):
        pairs += [(lvl, f"{lvl}_richness", f"{lvl}_richness"),
                  (lvl, f"{lvl}_shannon", f"{lvl}_shannon"),
                  (lvl, f"{lvl}_gini_simpson", f"{lvl}_gini_simpson"),
                  (lvl, f"{lvl}_gini_simpson_unbiased", f"{lvl}_gini_simpson")]
    for lvl, mcol, pcol in pairs:
        j = pd.concat([manual[mcol].rename("m"), pre[pcol].rename("p")],
                      axis=1, join="inner").dropna()
        if j.empty:
            continue
        d = (j.m - j.p).abs()
        rows.append({"level": lvl, "manual_metric": mcol, "resource_metric": pcol,
                     "n_runs": len(j), "pearson_r": j.m.corr(j.p),
                     "spearman_rho": j.m.corr(j.p, method="spearman"),
                     "median_abs_diff": d.median(), "max_abs_diff": d.max(),
                     "frac_abs_diff_lt_1e-4": (d < 1e-4).mean()})
    return pd.DataFrame(rows)
