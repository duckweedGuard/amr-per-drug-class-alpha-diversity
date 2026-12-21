"""Pipeline entry point.

Usage::

    python -m src.main                       # core analysis (precomputed diversity)
    python -m src.main --download            # download core data first
    python -m src.main --taxonomy-source rrna --download-rrna   # + Chao1 & manual validation
"""
from __future__ import annotations

# ================================ CONFIGURATION ================================
# Edit here (or use CLI flags). Every run writes the effective values to
# results/run_config.json.
CONFIG_OVERRIDES: dict = dict(
    random_state=42,
    body_site="stool",
    taxonomy_source="precomputed",   # "precomputed" | "rrna" (needs rRNA.tsv, adds Chao1)
    min_coverage_frac=0.0,           # e.g. 0.8 for a stricter ARG-detection sensitivity run
    gene_unit="gene",                # "allele" | "gene" | "family"
    min_class_prevalence=0.05,
    one_sample_per_subject=True,
    exclude_antibiotic_users=False,
    fdr_alpha=0.05,
    min_abs_rho=0.1,
    top_n_pairs=5,
    min_study_n=20,
)
# ===============================================================================

import argparse  # noqa: E402
import importlib  # noqa: E402
import json  # noqa: E402
import platform  # noqa: E402
import random  # noqa: E402
import sys  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from . import analysis, annotation, cohort, diversity, plotting, report  # noqa: E402
from .config import CMD_METADATA_FILE, ZENODO_RRNA_FILE, Config  # noqa: E402
from .download import download_all  # noqa: E402
from .inspect_data import run_inspection  # noqa: E402


def library_versions() -> str:
    """Return (and print) Python + library versions."""
    lines = [f"python {platform.python_version()} ({platform.platform()})"]
    for mod in ("numpy", "pandas", "scipy", "matplotlib", "seaborn", "statsmodels", "requests"):
        try:
            lines.append(f"{mod} {importlib.import_module(mod).__version__}")
        except Exception:  # noqa: BLE001
            lines.append(f"{mod} NOT INSTALLED")
    text = "\n".join(lines)
    print(text)
    return text


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    """Parse command-line flags."""
    p = argparse.ArgumentParser(description="AMR genes per drug class vs alpha-diversity")
    p.add_argument("--download", action="store_true", help="download core data first")
    p.add_argument("--download-rrna", action="store_true", help="also download rRNA.tsv (6.4 GB)")
    p.add_argument("--skip-inspect", action="store_true", help="skip the inspection step")
    p.add_argument("--taxonomy-source", choices=["precomputed", "rrna"])
    p.add_argument("--min-cov", type=float, help="min ARG reference coverage fraction")
    p.add_argument("--gene-unit", choices=["allele", "gene", "family"])
    p.add_argument("--body-site")
    p.add_argument("--exclude-antibiotic-users", action="store_true")
    p.add_argument("--all-samples-per-subject", action="store_true")
    return p.parse_args(argv)


def make_config(args: argparse.Namespace) -> Config:
    """Combine CONFIG_OVERRIDES with CLI flags."""
    cfg = Config(**CONFIG_OVERRIDES)
    if args.taxonomy_source:
        cfg.taxonomy_source = args.taxonomy_source
    if args.min_cov is not None:
        cfg.min_coverage_frac = args.min_cov
    if args.gene_unit:
        cfg.gene_unit = args.gene_unit
    if args.body_site:
        cfg.body_site = args.body_site
    if args.exclude_antibiotic_users:
        cfg.exclude_antibiotic_users = True
    if args.all_samples_per_subject:
        cfg.one_sample_per_subject = False
    return cfg


def get_diversity(cfg: Config, div_pre: pd.DataFrame, candidate_runs: set[str]
                  ) -> tuple[pd.DataFrame, list[str], pd.DataFrame | None, dict | None]:
    """Return per-run diversity table, metric columns, validation table, rRNA stats."""
    if cfg.taxonomy_source == "precomputed":
        cols = ["genus_shannon", "genus_richness", "genus_gini_simpson",
                "phylum_shannon", "phylum_richness"]
        return div_pre[cols], cols, None, None
    raw = cfg.raw_dir / ZENODO_RRNA_FILE
    cache = cfg.processed_dir / f"rRNA_counts_{cfg.body_site}.tsv.gz"
    stats = None
    if cache.exists():
        print(f"[rrna] using cached {cache.name}")
        rr = pd.read_csv(cache, sep="\t", dtype={"run_accession": str, "kma_version": str,
                                                 "genus_tax": str, "phylum_tax": str})
    elif raw.exists():
        print("[rrna] filtering rRNA.tsv (6.4 GB) - this takes a while")
        rr, stats = diversity.filter_rrna_to_runs(raw, candidate_runs, cache, cfg.rrna_chunksize)
    else:
        sys.exit("rRNA.tsv not found. Run `python -m src.download --with-rrna` or use "
                 "--taxonomy-source precomputed.")
    manual = diversity.manual_diversity_from_rrna(rr, div_pre.kma_version)
    validation = diversity.validate_against_precomputed(manual, div_pre)
    cols = ["genus_shannon", "genus_richness", "genus_chao1", "genus_gini_simpson",
            "phylum_shannon", "phylum_richness"]
    return manual[cols], cols, validation, stats


def run_pipeline(cfg: Config, args: argparse.Namespace) -> None:
    """Execute the full analysis and write all outputs to results/."""
    random.seed(cfg.random_state)
    np.random.seed(cfg.random_state)
    cfg.ensure_dirs()
    versions = library_versions()
    (cfg.results_dir / "versions.txt").write_text(versions + "\n")
    (cfg.results_dir / "run_config.json").write_text(json.dumps(cfg.to_dict(), indent=2))

    if args.download or args.download_rrna:
        download_all(cfg, include_rrna=args.download_rrna)
    if not args.skip_inspect:
        verdict = run_inspection(cfg)
        if not verdict["pass"].all():
            sys.exit("Suitability check FAILED (see results/suitability.csv); aborting.")

    raw = cfg.raw_dir
    print("[load] metadata, diversity, cMD")
    run_meta = pd.read_csv(raw / "metadata.tsv", sep="\t", dtype=str,
                           usecols=["run_accession", "host", "project_accession"])
    div_pre = diversity.load_precomputed_diversity(raw / "diversity.tsv")
    cmd_runs = cohort.load_cmd_runs(raw / CMD_METADATA_FILE)
    candidate = set(cmd_runs.loc[cmd_runs.body_site == cfg.body_site, "run_accession"])

    div, div_cols, validation, rrna_stats = get_diversity(cfg, div_pre, candidate)
    coh, flow = cohort.build_cohort(cfg, cmd_runs, run_meta,
                                    div_pre[div_pre.index.isin(div.index)])
    runs = coh.run_accession.tolist()
    flow.to_csv(cfg.results_dir / "cohort_flow.csv", index=False)
    print(flow.to_string(index=False))

    print("[annot] ResFinder classes")
    anno = annotation.load_resfinder_annotation(raw / "ResFinder_anno.tsv")
    cmap = annotation.build_gene_class_map(anno)
    hits = annotation.load_arg_hits(raw / "ARG.tsv", runs)
    arg_kma = hits.groupby("run_accession").kma_version.first()
    div_kma = coh.set_index("run_accession").kma_version.reindex(arg_kma.index)
    ann_qc, unmapped = annotation.annotation_qc(cmap, hits.refSequence.unique())
    ann_qc["runs_with_ARG_vs_diversity_kma_mismatch"] = int((arg_kma != div_kma).sum())
    hits_f = annotation.filter_hits(hits, cfg.min_coverage_frac)
    ann_qc["hits_before_coverage_filter"] = int(len(hits))
    ann_qc["hits_after_coverage_filter"] = int(len(hits_f))
    unmapped.to_csv(cfg.results_dir / "unmapped_args.csv", index=False)
    cmap.to_csv(cfg.processed_dir / "arg_drug_class_map.csv", index=False)

    counts = annotation.count_unique_per_class(hits_f, cmap, runs, unit=cfg.gene_unit)
    fam_counts = annotation.count_unique_per_class(hits_f, cmap, runs, unit="family")
    classes = [c for c in counts.columns if c not in ("ALL_ARGS", "UNANNOTATED")]
    prev = pd.DataFrame({"drug_class": counts.columns,
                         "prevalence": (counts > 0).mean().to_numpy(),
                         "mean_distinct_genes": counts.mean().to_numpy(),
                         "max_distinct_genes": counts.max().to_numpy()})
    tested = [c for c in classes if (counts[c] > 0).mean() >= cfg.min_class_prevalence]
    prev["tested"] = prev.drug_class.isin(tested + ["ALL_ARGS"])
    prev = prev.sort_values("prevalence", ascending=False).reset_index(drop=True)
    prev.to_csv(cfg.results_dir / "class_prevalence.csv", index=False)
    amr_cols = tested + ["ALL_ARGS"]

    table = coh.set_index("run_accession").join(div[div_cols]).join(counts[amr_cols])
    table["log10_total_fragments"] = np.log10(table.total_fragments.astype(float))
    table = table.reset_index()
    table.to_csv(cfg.processed_dir / "analysis_table.csv", index=False)
    fam_counts.to_csv(cfg.processed_dir / "family_counts.csv")
    depth_corr = pd.DataFrame(
        [(c, *analysis.spearman_pair(table[c], table.log10_total_fragments)[:2])
         for c in div_cols + ["ALL_ARGS"]], columns=["variable", "rho_vs_depth", "p_value"])
    depth_corr.to_csv(cfg.results_dir / "depth_correlations.csv", index=False)

    print(f"[stats] {len(div_cols)} metrics x {len(amr_cols)} AMR columns, n = {len(table):,}")
    a = cfg.fdr_alpha
    corr = analysis.correlation_table(table, div_cols, amr_cols, a)
    corr.to_csv(cfg.results_dir / "correlation_table.csv", index=False)
    partial = analysis.partial_correlation_table(table, div_cols, amr_cols,
                                                 "log10_total_fragments", a)
    partial.to_csv(cfg.results_dir / "partial_correlation_table.csv", index=False)
    fam_cls = [c for c in fam_counts.columns if c in tested]
    fam_table = (coh.set_index("run_accession").join(div[div_cols])
                 .join(fam_counts[fam_cls + ["ALL_ARGS"]]))
    analysis.correlation_table(fam_table, div_cols, fam_cls + ["ALL_ARGS"], a).to_csv(
        cfg.results_dir / "correlation_table_family_level.csv", index=False)

    crit_p = analysis.bh_critical_p(corr.p_value, corr.q_value, a)
    top_pairs, top_sig = analysis.select_top_pairs(corr, cfg.top_n_pairs, a)
    print("[robust] leave-one-out, leave-one-study-out, meta-analysis")
    loo = analysis.leave_one_out_table(table, top_pairs, crit_p)
    loo.to_csv(cfg.results_dir / "leave_one_out.csv", index=False)
    loso, loso_sum = analysis.leave_one_study_out(table, top_pairs, crit_p)
    loso.to_csv(cfg.results_dir / "leave_one_study_out.csv", index=False)
    loso_sum.to_csv(cfg.results_dir / "leave_one_study_out_summary.csv", index=False)
    per_study, meta = analysis.per_study_meta(table, div_cols, amr_cols, "study_name",
                                              cfg.min_study_n, a)
    per_study.to_csv(cfg.results_dir / "per_study_correlations.csv", index=False)
    meta.to_csv(cfg.results_dir / "meta_analysis.csv", index=False)
    msplit = analysis.median_split_table(table, div_cols, amr_cols, a)
    msplit.to_csv(cfg.results_dir / "median_split_tests.csv", index=False)
    table["control_status"] = np.where(table.is_control, "control", "non-control")
    sub = analysis.subgroup_correlations(table, div_cols, amr_cols, "control_status", a)
    sub.to_csv(cfg.results_dir / "subgroup_correlations.csv", index=False)
    if validation is not None:
        validation.to_csv(cfg.results_dir / "diversity_validation.csv", index=False)

    print("[plots]")
    fd = cfg.figures_dir
    plotting.plot_correlation_heatmap(
        corr, fd / "heatmap_spearman.png",
        f"Spearman: diversity vs distinct AMR genes ({cfg.body_site}, n={len(table):,})")
    plotting.plot_correlation_heatmap(partial, fd / "heatmap_partial_spearman.png",
                                      "Partial Spearman | log10 sequencing depth")
    plotting.plot_top_pair_scatters(table, top_pairs, corr, fd, cfg.random_state, top_sig)
    plotting.plot_median_split_boxplots(table, div_cols, amr_cols, msplit, fd)
    plotting.plot_loso(loso, fd / "leave_one_study_out.png")
    if top_pairs:
        plotting.plot_forest(per_study, meta, top_pairs[0], fd / "forest_top_pair.png")

    sub_top = sub.merge(pd.DataFrame(top_pairs, columns=["diversity_metric", "drug_class"]))
    ctx = {
        "versions": versions, "flow": flow, "n_samples": len(table),
        "n_studies": int(table.study_name.nunique()),
        "n_zero_arg": int((table["ALL_ARGS"] == 0).sum()),
        "host_counts": table.host.value_counts().rename_axis("host").reset_index(),
        "ann_qc": ann_qc, "prevalence": prev, "div_cols": div_cols, "depth_corr": depth_corr,
        "validation": validation, "rrna_stats": rrna_stats, "corr": corr, "partial": partial,
        "meta": meta, "top_pairs": top_pairs, "top_sig": top_sig, "loo": loo,
        "loso_summary": loso_sum, "msplit": msplit,
        "subgroup_top": sub_top[["control_status", "diversity_metric", "drug_class", "n",
                                 "rho", "p_value", "q_value"]],
    }
    out = report.write_summary(cfg, ctx)
    print(f"[done] report written to {out}")


def main(argv: list[str] | None = None) -> None:
    """CLI entry point."""
    args = parse_args(argv)
    run_pipeline(make_config(args), args)


if __name__ == "__main__":
    main()
