"""Build the analysis cohort by linking cMD sample metadata to Martiny runs.

Unit of analysis: one sequencing run per biological sample (the run with the
most trimmed fragments), and - by default - one sample per subject (random,
fixed ``random_state``) to avoid pseudo-replication in longitudinal studies.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from .config import Config

CMD_KEEP = ["study_name", "sample_id", "subject_id", "body_site", "study_condition", "disease",
            "antibiotics_current_use", "age_category", "country", "non_westernized"]


def load_cmd_runs(path: Path) -> pd.DataFrame:
    """Read cMD sampleMetadata and explode ``NCBI_accession`` into one row per run."""
    df = pd.read_csv(path, low_memory=False)
    df = df[CMD_KEEP + ["NCBI_accession"]].copy()
    df["run_accession"] = df.NCBI_accession.astype(str).str.split(";")
    df = df.explode("run_accession")
    df["run_accession"] = df.run_accession.str.strip()
    df = df[df.run_accession.str.match(r"^[SED]RR\d+$", na=False)]
    return df.drop(columns="NCBI_accession").reset_index(drop=True)


def build_cohort(cfg: Config, cmd_runs: pd.DataFrame, run_meta: pd.DataFrame,
                 div_pre: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (cohort table, sample-flow table).

    Steps: body-site filter -> drop runs mapping to >1 cMD sample -> keep runs in
    Martiny metadata -> keep runs with genus diversity -> representative run per
    sample -> optional antibiotic filter -> optional one sample per subject.
    """
    flow: list[tuple[str, int, int]] = []

    def log(step: str, d: pd.DataFrame) -> None:
        flow.append((step, int(d.run_accession.nunique()), int(d.sample_key.nunique())))

    r = cmd_runs[cmd_runs.body_site == cfg.body_site].copy()
    r["sample_key"] = r.study_name.astype(str) + "::" + r.sample_id.astype(str)
    log(f"cMD runs with body_site == '{cfg.body_site}'", r)
    amb = r.groupby("run_accession").sample_key.nunique()
    r = r[~r.run_accession.isin(amb[amb > 1].index)].drop_duplicates("run_accession")
    log("drop runs linked to >1 cMD sample", r)
    r = r.merge(run_meta[["run_accession", "host", "project_accession"]],
                on="run_accession", how="inner")
    log("run present in Martiny metadata.tsv", r)
    r = r[r.run_accession.isin(div_pre.index)]
    r = r.join(div_pre[["total_fragments", "kma_version"]], on="run_accession")
    log("run has genus diversity in diversity.tsv", r)
    r = (r.sort_values(["sample_key", "total_fragments", "run_accession"],
                       ascending=[True, False, True])
         .drop_duplicates("sample_key"))
    log("one run per sample (max trimmed fragments)", r)
    if cfg.exclude_antibiotic_users:
        r = r[r.antibiotics_current_use.astype(str) != "yes"]
        log("exclude antibiotics_current_use == 'yes'", r)
    if cfg.one_sample_per_subject:
        subj = r.subject_id.astype(str).where(r.subject_id.notna(), r.sample_id.astype(str))
        r["subject_key"] = r.study_name.astype(str) + "::" + subj
        r = r.sort_values(["subject_key", "sample_key"])
        r = r.groupby("subject_key", group_keys=False).sample(n=1, random_state=cfg.random_state)
        log(f"one sample per subject (random_state={cfg.random_state})", r)
    r["is_control"] = r.study_condition.astype(str).eq("control")
    r = r.sort_values("sample_key").reset_index(drop=True)
    return r, pd.DataFrame(flow, columns=["step", "n_runs", "n_samples"])
