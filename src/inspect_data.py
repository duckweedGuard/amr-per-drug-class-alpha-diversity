"""Inspect the raw tables and decide whether they are suitable for the analysis.

Prints (and writes to ``results/inspection_report.txt``) table dimensions,
column names, dtypes, missing values, host/sample-origin counts, linkage between
tables, and a pass/fail verdict for the five suitability criteria
(``results/suitability.csv``).

Usage::

    python -m src.inspect_data
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from .config import CMD_METADATA_FILE, ZENODO_RRNA_FILE, Config


class Report:
    """Collect printed lines so that they can also be written to a file."""

    def __init__(self) -> None:
        self.lines: list[str] = []

    def line(self, *parts: object) -> None:
        """Print and store one line."""
        text = " ".join(str(p) for p in parts)
        print(text)
        self.lines.append(text)

    def section(self, title: str) -> None:
        """Print a section header."""
        self.line("")
        self.line("=" * 78)
        self.line(title)
        self.line("=" * 78)

    def save(self, path: Path) -> None:
        """Write all collected lines to ``path``."""
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(self.lines) + "\n")


def describe_table(df: pd.DataFrame, name: str, rep: Report) -> None:
    """Report shape, dtypes and missing-value counts of ``df``."""
    rep.line(f"[{name}] shape = {df.shape[0]:,} rows x {df.shape[1]} columns")
    miss = df.isna().sum()
    info = pd.DataFrame({"dtype": df.dtypes.astype(str), "n_missing": miss,
                         "pct_missing": (100 * miss / max(len(df), 1)).round(2)})
    rep.line(info.to_string())


def inspect_metadata(path: Path, rep: Report) -> pd.DataFrame:
    """Load and summarise Martiny ``metadata.tsv`` (one row per sequencing run)."""
    rep.section("metadata.tsv  (Martiny et al. 2022)")
    df = pd.read_csv(path, sep="\t", low_memory=False)
    describe_table(df, "metadata", rep)
    rep.line(f"unique runs = {df.run_accession.nunique():,}; samples = "
             f"{df.sample_accession.nunique():,}; projects = {df.project_accession.nunique():,}")
    rep.line(f"distinct 'host' labels = {df.host.nunique():,}. Top 30:")
    rep.line(df.host.value_counts(dropna=False).head(30).to_string())
    rep.line("continent counts:")
    rep.line(df.continent.value_counts(dropna=False).to_string())
    return df


def inspect_annotation(path: Path, rep: Report) -> pd.DataFrame:
    """Load and summarise ``ResFinder_anno.tsv`` (long format: gene, anno_type, anno_value)."""
    rep.section("ResFinder_anno.tsv")
    df = pd.read_csv(path, sep="\t", dtype=str)
    describe_table(df, "ResFinder_anno", rep)
    rep.line("annotation types:")
    rep.line(df.anno_type.value_counts().to_string())
    cls = df[df.anno_type == "Class"]
    rep.line(f"ARG reference sequences = {df.gene.nunique():,}; "
             f"with a Class record = {cls.gene.nunique():,}")
    rep.line("number of Class records per reference sequence:")
    rep.line(cls.groupby("gene").size().value_counts().sort_index().to_string())
    rep.line("Class label counts (one reference may carry several classes):")
    rep.line(cls.anno_value.value_counts().to_string())
    return df


def inspect_arg(path: Path, rep: Report) -> pd.DataFrame:
    """Load and summarise ``ARG.tsv`` (one row per run x ARG reference hit)."""
    rep.section("ARG.tsv")
    cat = {c: "category" for c in ("run_accession", "sample_accession", "project_accession",
                                   "run_date", "kma_version", "refSequence")}
    df = pd.read_csv(path, sep="\t", dtype=cat)
    describe_table(df, "ARG", rep)
    rep.line(f"runs with >=1 ARG hit = {df.run_accession.nunique():,}; distinct ARG references = "
             f"{df.refSequence.nunique():,}")
    rep.line("fragmentCountAln (read count) summary:")
    rep.line(df.fragmentCountAln.describe().to_string())
    cov = df.refCoveredPositions / df.refSequence_length
    rep.line("coverage fraction (refCoveredPositions/refSequence_length) summary:")
    rep.line(cov.describe().to_string())
    return df


def inspect_diversity(path: Path, rep: Report) -> pd.DataFrame:
    """Load and summarise ``diversity.tsv`` (run x category: ARG / Genera / Phyla)."""
    rep.section("diversity.tsv")
    df = pd.read_csv(path, sep="\t", dtype={"run_accession": str, "kma_version": str})
    describe_table(df, "diversity", rep)
    rep.line("rows per category:")
    rep.line(df.category.value_counts().to_string())
    dup = df.duplicated(["run_accession", "category"]).sum()
    rep.line(f"(run, category) pairs present under >1 kma_version: {dup:,} "
             "(pipeline keeps the highest kma_version per run)")
    rep.line(df.groupby("category")[["n", "Shannon", "Simpson"]].describe().T.to_string())
    return df


def inspect_cmd(path: Path, rep: Report) -> pd.DataFrame:
    """Load curatedMetagenomicData sample metadata and explode run accessions."""
    rep.section("curatedMetagenomicData sampleMetadata.csv (pinned commit)")
    df = pd.read_csv(path, low_memory=False)
    rep.line(f"[cMD] shape = {df.shape[0]:,} x {df.shape[1]}; studies = {df.study_name.nunique()}")
    key = ["study_name", "sample_id", "subject_id", "body_site", "study_condition",
           "antibiotics_current_use", "NCBI_accession"]
    rep.line(df[key].isna().sum().rename("n_missing").to_string())
    rep.line("body_site counts:")
    rep.line(df.body_site.value_counts(dropna=False).to_string())
    runs = df.assign(run_accession=df.NCBI_accession.astype(str).str.split(";"))
    runs = runs.explode("run_accession")
    runs["run_accession"] = runs.run_accession.str.strip()
    runs = runs[runs.run_accession.str.match(r"^[SED]RR\d+$", na=False)]
    rep.line(f"cMD samples exploded to {len(runs):,} run accessions")
    return runs


def evaluate_suitability(meta: pd.DataFrame, anno: pd.DataFrame, arg: pd.DataFrame,
                         div: pd.DataFrame, cmd_runs: pd.DataFrame, body_site: str,
                         rrna_present: bool, rep: Report) -> pd.DataFrame:
    """Evaluate the five data-suitability criteria and return a verdict table."""
    rep.section(f"LINKAGE + SUITABILITY (target cohort: cMD body_site == '{body_site}')")
    arg_runs = set(arg.run_accession.astype(str).unique())
    gen_runs = set(div.loc[div.category == "Genera", "run_accession"])
    meta_runs = set(meta.run_accession)
    tgt = cmd_runs[cmd_runs.body_site == body_site]
    tgt_runs = set(tgt.run_accession)
    in_meta = tgt_runs & meta_runs
    with_div = in_meta & gen_runs
    with_arg = with_div & arg_runs
    rep.line(f"cMD {body_site} runs: {len(tgt_runs):,} (samples {tgt.sample_id.nunique():,}, "
             f"studies {tgt.study_name.nunique()})")
    rep.line(f"  ... present in Martiny metadata : {len(in_meta):,}")
    rep.line(f"  ... with genus diversity        : {len(with_div):,}")
    rep.line(f"  ... with >=1 ARG hit            : {len(with_arg):,}")
    rep.line(f"ARG runs that have a genus-diversity row (whole resource): "
             f"{len(arg_runs & gen_runs):,} / {len(arg_runs):,}")
    m = meta[meta.run_accession.isin(in_meta)]
    rep.line(f"Martiny 'host' label of linked cMD {body_site} runs:")
    rep.line(m.host.value_counts().head(10).to_string())

    cls = anno[anno.anno_type == "Class"]
    refs_obs = set(arg.refSequence.astype(str).unique())
    refs_cls = set(cls.loc[~cls.anno_value.isin(["Missing", "Unknown"]), "gene"])
    frac_cls = len(refs_obs & refs_cls) / max(len(refs_obs), 1)
    refs_any = set(anno.gene)
    rep.line(f"observed ARG references with a non-missing Class: {len(refs_obs & refs_cls):,} / "
             f"{len(refs_obs):,} ({100 * frac_cls:.2f}%); references absent from annotation: "
             f"{len(refs_obs - refs_any)}")

    crit = [
        ("1 sample pairing", len(with_arg) > 100,
         f"{len(with_arg):,} cMD {body_site} runs have both ARG hits and genus diversity "
         "(shared run_accession)"),
        ("2 taxonomic resolution", "Genera" in set(div.category),
         "diversity.tsv has genus-level richness/Shannon/Simpson" +
         ("; rRNA.tsv (genus counts) present" if rrna_present else
          "; rRNA.tsv not downloaded (needed only for Chao1/manual validation)")),
        ("3 ARG quantification",
         "fragmentCountAln" in arg.columns and bool(arg.fragmentCountAln.notna().all()),
         f"ARG.tsv fragmentCountAln: {arg.fragmentCountAln.notna().sum():,} non-missing read counts"),
        ("4 drug-class annotation", frac_cls >= 0.9,
         f"ResFinder Class covers {100 * frac_cls:.2f}% of observed ARG references"),
        ("5 metadata / origin", "host" in meta.columns and len(in_meta) > 100,
         f"Martiny host labels + cMD body_site/study/subject for {len(in_meta):,} runs"),
    ]
    out = pd.DataFrame(crit, columns=["criterion", "pass", "evidence"])
    rep.line(out.to_string(index=False))
    rep.line("OVERALL: " + ("PASS - proceed with Martiny 2022 + cMD linkage" if out["pass"].all()
                            else "FAIL - see criteria above; use the fallback dataset"))
    return out


def run_inspection(cfg: Config) -> pd.DataFrame:
    """Run all inspection steps; save the text report and suitability table."""
    cfg.ensure_dirs()
    rep = Report()
    raw = cfg.raw_dir
    needed = ["metadata.tsv", "ResFinder_anno.tsv", "ARG.tsv", "diversity.tsv", CMD_METADATA_FILE]
    missing = [f for f in needed if not (raw / f).exists()]
    if missing:
        raise FileNotFoundError(f"Missing raw files {missing}; run `python -m src.download` first.")
    meta = inspect_metadata(raw / "metadata.tsv", rep)
    anno = inspect_annotation(raw / "ResFinder_anno.tsv", rep)
    arg = inspect_arg(raw / "ARG.tsv", rep)
    div = inspect_diversity(raw / "diversity.tsv", rep)
    cmd_runs = inspect_cmd(raw / CMD_METADATA_FILE, rep)
    rrna = raw / ZENODO_RRNA_FILE
    if rrna.exists():
        rep.section("rRNA.tsv (first 5 rows)")
        rep.line(pd.read_csv(rrna, sep="\t", nrows=5).to_string())
    verdict = evaluate_suitability(meta, anno, arg, div, cmd_runs, cfg.body_site,
                                   rrna.exists(), rep)
    rep.save(cfg.results_dir / "inspection_report.txt")
    verdict.to_csv(cfg.results_dir / "suitability.csv", index=False)
    return verdict


if __name__ == "__main__":
    run_inspection(Config())
