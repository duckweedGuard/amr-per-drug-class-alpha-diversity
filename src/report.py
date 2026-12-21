"""Generate ``results/summary.md`` exclusively from computed pipeline outputs."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .config import CMD_METADATA_URL, ZENODO_DOI, Config


def df_to_md(df: pd.DataFrame, floatfmt: str = "{:.3g}", max_rows: int | None = None) -> str:
    """Render a DataFrame as a GitHub-flavoured Markdown table (no extra deps)."""
    if df is None or df.empty:
        return "_(empty)_"
    if max_rows is not None:
        df = df.head(max_rows)

    def fmt(v: object) -> str:
        if isinstance(v, (float, np.floating)):
            return "" if not np.isfinite(v) else floatfmt.format(v)
        return str(v)

    cols = list(df.columns)
    lines = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(fmt(r[c]) for c in cols) + " |")
    return "\n".join(lines)


def _direction_counts(t: pd.DataFrame, alpha: float, min_abs: float) -> dict:
    t = t[t.drug_class != "ALL_ARGS"]
    sig = t[t.q_value <= alpha]
    rel = sig[sig["rho"].abs() >= min_abs]
    return {"tests": len(t), "sig": len(sig), "sig_neg": int((sig.rho < 0).sum()),
            "sig_pos": int((sig.rho > 0).sum()), "rel": len(rel),
            "rel_neg": int((rel.rho < 0).sum()), "rel_pos": int((rel.rho > 0).sum())}


def _call(x: dict) -> str:
    if x["rel"] == 0:
        return "none"
    if x["rel_pos"] == 0 or x["rel_neg"] >= 2 * x["rel_pos"]:
        return "negative"
    if x["rel_neg"] == 0 or x["rel_pos"] >= 2 * x["rel_neg"]:
        return "positive"
    return "mixed"


def interpret(corr: pd.DataFrame, partial: pd.DataFrame, meta: pd.DataFrame,
              alpha: float, min_abs: float) -> tuple[str, list[str]]:
    """Rule-based verdict derived from the correlation outputs.

    A pair is 'practically relevant' if BH q <= alpha AND |rho| >= min_abs.
    Note: as formulated, H1 and H2 both predict a NEGATIVE Spearman rho between
    diversity and AMR counts; the sign alone cannot separate them.
    """
    c = _direction_counts(corr, alpha, min_abs)
    p = _direction_counts(partial, alpha, min_abs)
    m = _direction_counts(meta.rename(columns={"rho_pooled": "rho"}), alpha, min_abs)
    lines = [
        f"- Pooled Spearman (per-class pairs, excl. ALL_ARGS): {c['sig']}/{c['tests']} "
        f"BH-significant ({c['sig_neg']} negative, {c['sig_pos']} positive); with "
        f"|rho| >= {min_abs}: {c['rel']} ({c['rel_neg']} negative, {c['rel_pos']} positive).",
        f"- Depth-adjusted partial Spearman: {p['sig']}/{p['tests']} significant "
        f"({p['sig_neg']} neg, {p['sig_pos']} pos); |rho| >= {min_abs}: {p['rel']} "
        f"({p['rel_neg']} neg, {p['rel_pos']} pos).",
        f"- Within-study random-effects meta-analysis: {m['sig']}/{m['tests']} significant "
        f"({m['sig_neg']} neg, {m['sig_pos']} pos); |pooled rho| >= {min_abs}: {m['rel']} "
        f"({m['rel_neg']} neg, {m['rel_pos']} pos).",
    ]
    calls = {"pooled": _call(c), "depth-adjusted": _call(p), "within-study meta": _call(m)}
    lines.append(f"- Predominant direction of practically relevant associations: {calls}.")
    main = calls["pooled"]
    if main == "none":
        verdict = ("**H0 is not rejected in practical terms**: no diversity x drug-class pair "
                   f"reaches |rho| >= {min_abs} after BH correction"
                   + (" (some pairs are statistically significant with negligible effect sizes)."
                      if c["sig"] else "."))
    elif main == "negative":
        verdict = ("**Negative association predominates** - the direction predicted by H1 "
                   "(diversity as barrier) and H2 (dysbiosis-associated enrichment); the two are "
                   "not distinguishable by the sign of rho (see control vs non-control rows).")
    elif main == "positive":
        verdict = ("**Positive association predominates** - this contradicts both H1 and H2: "
                   "more diverse communities carry MORE distinct AMR genes per class "
                   "(consistent with a 'diversity as reservoir / more hosts, more genes' view).")
    else:
        verdict = ("**Mixed directions** across drug classes - no single hypothesis is "
                   "supported overall.")
    if len(set(calls.values())) == 1:
        verdict += (" The direction is consistent across pooled, depth-adjusted and "
                    "within-study analyses.")
    else:
        verdict += (" CAUTION: the direction is NOT consistent across pooled, depth-adjusted "
                    "and within-study analyses, which points to confounding (sequencing depth "
                    "and/or between-study effects); interpret the pooled result with care.")
    return verdict, lines


def write_summary(cfg: Config, ctx: dict) -> Path:
    """Write results/summary.md from the objects collected in ``main.run_pipeline``."""
    a = cfg.fdr_alpha
    corr, partial, meta = ctx["corr"], ctx["partial"], ctx["meta"]
    verdict, lines = interpret(corr, partial, meta, a, cfg.min_abs_rho)
    cols = ["diversity_metric", "drug_class", "n", "rho", "ci_low", "ci_high",
            "p_value", "q_value", "significant"]
    ms = ctx["msplit"]
    md: list[str] = [
        "# AMR genes per drug class vs. microbiome alpha-diversity - auto-generated summary", "",
        "_Every number below was produced by `python -m src.main` from the downloaded public "
        "data. Do not edit by hand; re-run the pipeline instead._", "",
        "## 1. Data", "",
        f"- Primary: Martiny et al. 2022 curated resistome resource, Zenodo DOI {ZENODO_DOI} "
        "(ARG.tsv, diversity.tsv, ResFinder_anno.tsv, metadata.tsv; CC-BY-4.0).",
        f"- Cohort definition: curatedMetagenomicData 3 sampleMetadata ({CMD_METADATA_URL}).",
        f"- Body site: `{cfg.body_site}`; taxonomy source: `{cfg.taxonomy_source}`; "
        f"distinct-gene unit: `{cfg.gene_unit}`; min ARG coverage fraction: "
        f"{cfg.min_coverage_frac}; one sample per subject: {cfg.one_sample_per_subject}.",
        "", "### Sample flow", "", df_to_md(ctx["flow"]), "",
        f"Final cohort: **{ctx['n_samples']:,} samples** from **{ctx['n_studies']} studies**; "
        f"{ctx['n_zero_arg']:,} samples had no ARG hit (all counts = 0).", "",
        "Martiny `host` label of the final cohort:", "", df_to_md(ctx["host_counts"]), "",
        "## 2. ARG annotation (ResFinder classes from the dataset)", "",
        df_to_md(pd.DataFrame(list(ctx["ann_qc"].items()), columns=["quantity", "value"])), "",
        "Class prevalence (fraction of samples with >=1 distinct gene); `tested` = included "
        f"in correlation analysis (prevalence >= {cfg.min_class_prevalence}):", "",
        df_to_md(ctx["prevalence"]), "",
        "## 3. Alpha-diversity", "", f"Metrics tested: {', '.join(ctx['div_cols'])}.", "",
        "Spearman correlation between diversity metrics and sequencing depth "
        "(log10 trimmed fragments):", "", df_to_md(ctx["depth_corr"]), "",
    ]
    if ctx.get("validation") is not None and len(ctx["validation"]):
        md += ["Manual (rRNA.tsv) vs precomputed (diversity.tsv) values:", "",
               df_to_md(ctx["validation"]), ""]
        if ctx.get("rrna_stats"):
            md += [f"rRNA filtering: {ctx['rrna_stats']}", ""]
    else:
        md += ["Precomputed values from diversity.tsv were used "
               "(Chao1 and manual validation require `--taxonomy-source rrna`).", ""]
    md += [
        "## 4. Spearman correlations (BH-FDR over all pairs)", "",
        f"Full table: `results/correlation_table.csv` ({len(corr)} rows). "
        f"Significant pairs (q <= {a}): {int(corr.significant.sum())}.", "",
        "![heatmap](figures/heatmap_spearman.png)", "",
        "Top 25 pairs by q-value:", "", df_to_md(corr[cols], max_rows=25), "",
        "### Depth-adjusted partial Spearman (covariate: log10 trimmed fragments)", "",
        "![heatmap](figures/heatmap_partial_spearman.png)", "",
        df_to_md(partial[["diversity_metric", "drug_class", "n", "rho", "p_value", "q_value",
                          "significant"]], max_rows=25), "",
        f"### Within-study random-effects meta-analysis (studies with n >= {cfg.min_study_n})",
        "", df_to_md(meta[["diversity_metric", "drug_class", "k", "rho_pooled", "ci_low",
                           "ci_high", "I2", "p_value", "q_value"]], max_rows=25), "",
        "## 5. Top pairs, median split and robustness", "",
        ("Top pairs (BH-significant, largest |rho|): " if ctx["top_sig"] else
         "Top pairs (NONE significant - largest |rho| shown): ")
        + ", ".join(f"`{x} ~ {d}`" for d, x in ctx["top_pairs"]), "",
        "![scatter](figures/scatter_top_pairs_panel.png)", "",
        "### Median-split Mann-Whitney tests (significant, by |rank-biserial|, first 25)", "",
        df_to_md(ms[ms.significant].assign(_a=ms.rank_biserial.abs())
                 .sort_values("_a", ascending=False)[
                     ["diversity_metric", "drug_class", "median_low", "median_high",
                      "mean_low", "mean_high", "rank_biserial", "q_value"]], max_rows=25), "",
        "### Leave-one-out (sample-level exact jackknife)", "",
        df_to_md(ctx["loo"].drop(columns=["most_influential_sample"])), "",
        "### Leave-one-study-out", "", df_to_md(ctx["loso_summary"]), "",
        "![loso](figures/leave_one_study_out.png)", "",
        "### Controls vs. non-controls (H2 check), top pairs", "",
        df_to_md(ctx["subgroup_top"]), "",
        "## 6. Interpretation (rule-based, from the tables above)", "", *lines, "", verdict, "",
        "Hypothesis note: as worded, H1 and H2 both predict a negative diversity-AMR "
        "correlation. H2 additionally implies that the association is driven by dysbiotic "
        "(e.g. disease/antibiotic) samples; compare the control vs non-control rows above.", "",
        "## 7. Limitations", "",
        "- Cross-sectional, observational data pooled across studies with different protocols; "
        "correlations are not causal.",
        "- Detected distinct ARGs and detected genera both increase with sequencing depth; "
        "compare raw vs depth-adjusted results.",
        "- Taxonomy comes from KMA mapping of reads to SILVA rRNA (genus level), not MetaPhlAn; "
        "rRNA copy-number variation and eukaryotic rRNA reads (diet, fungi) are included as in "
        "the resource.",
        "- ResFinder covers acquired ARGs only (no chromosomal point mutations, few intrinsic "
        "efflux genes); 'Multidrug' is not a ResFinder class. Multi-class genes count towards "
        "each class.",
        "- KMA read counts are fractional; Chao1 uses integerised counts.",
        "- Gene/family units are derived from ResFinder identifiers (family = name heuristic).",
        "- Runs without any ARG hit are treated as zero counts.", "",
        "## 8. Reproducibility", "", "```", ctx["versions"], "```", "",
        "Run configuration: `results/run_config.json`.", "",
    ]
    out = cfg.results_dir / "summary.md"
    out.write_text("\n".join(md))
    return out
