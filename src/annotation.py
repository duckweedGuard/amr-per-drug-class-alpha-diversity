"""Map ARG reference sequences to antimicrobial drug classes and count distinct genes.

Uses the dataset's own ResFinder annotation (``ResFinder_anno.tsv``, anno_type ==
"Class"). No class is ever guessed: references whose class is "Missing" (or that
have no Class record) are reported as unannotated, written to
``results/unmapped_args.csv`` and excluded from per-class counts (they still
count towards ``ALL_ARGS``).

Units of a "distinct AMR gene" (``Config.gene_unit``):
* ``allele`` - the ResFinder reference sequence itself (e.g. ``blaTEM-1B_1_AY458016``)
* ``gene``   - allele id with variant number and accession stripped (``blaTEM-1B``) [default]
* ``family`` - name-based heuristic grouping (``blaTEM``); see :func:`gene_family`
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Iterable

import pandas as pd

ALLELE_RE = re.compile(r"^(?P<gene>.+?)_(?P<variant>\d+)_(?P<accession>.+)$")
UNANNOTATED_LABELS = {"Missing", "Unknown", "", "NO_CLASS_RECORD"}
UNIT_COLUMN = {"allele": "refSequence", "gene": "gene", "family": "family"}


def load_resfinder_annotation(path: Path) -> pd.DataFrame:
    """Read the long-format ResFinder annotation table."""
    return pd.read_csv(path, sep="\t", dtype=str)


def parse_allele_id(ref: str) -> tuple[str, str, str | None, str | None]:
    """Split a ResFinder id ``<gene>_<variant>_<accession>``.

    Returns ``(ref, gene, variant, accession)``; if the id cannot be parsed the
    gene name equals the full reference id (never silently dropped).
    """
    m = ALLELE_RE.match(ref)
    if not m:
        return ref, ref, None, None
    return ref, m.group("gene"), m.group("variant"), m.group("accession")


def gene_family(gene: str) -> str:
    """Heuristic, name-based gene family (documented, not an ontology mapping).

    Rules: strip a trailing ``-<number>[.<number>][letter]`` allele designator
    (``blaTEM-1B``->``blaTEM``, ``blaCTX-M-15``->``blaCTX-M``, ``mcr-1.1``->``mcr``)
    and trailing digits of ``qnr`` genes (``qnrB59``->``qnrB``). Names such as
    ``tet(M)`` or ``erm(B)`` are already family-level and are left unchanged.
    """
    g = re.sub(r"-\d+(\.\d+)?[A-Za-z]?$", "", gene)
    g = re.sub(r"^(qnr[A-Z])\d+$", r"\1", g)
    return g


def build_gene_class_map(anno: pd.DataFrame) -> pd.DataFrame:
    """Return one row per (reference sequence, drug class).

    Multi-class references (e.g. erm genes: Macrolide, Lincosamide,
    Streptogramin_B) yield several rows and therefore count towards each class.
    """
    refs = pd.Series(anno["gene"].unique())
    parsed = pd.DataFrame([parse_allele_id(r) for r in refs],
                          columns=["refSequence", "gene", "variant", "accession"])
    parsed["family"] = parsed["gene"].map(gene_family)
    cls = (anno.loc[anno.anno_type == "Class", ["gene", "anno_value"]]
           .rename(columns={"gene": "refSequence", "anno_value": "drug_class"})
           .drop_duplicates())
    out = parsed.merge(cls, on="refSequence", how="left")
    out["drug_class"] = out["drug_class"].fillna("NO_CLASS_RECORD")
    out["annotated"] = ~out["drug_class"].isin(UNANNOTATED_LABELS)
    return out


def annotation_qc(class_map: pd.DataFrame,
                  observed_refs: Iterable[str]) -> tuple[dict, pd.DataFrame]:
    """Summarise annotation coverage of the ARG references observed in the cohort.

    Returns a dict of counts and a DataFrame of unannotated / unknown references.
    """
    obs = pd.Series(sorted(set(map(str, observed_refs))), name="refSequence")
    known = set(class_map.refSequence)
    ann_refs = set(class_map.loc[class_map.annotated, "refSequence"])
    not_in_anno = obs[~obs.isin(known)]
    unann = class_map[class_map.refSequence.isin(obs) & ~class_map.refSequence.isin(ann_refs)]
    unmapped = pd.concat([
        unann[["refSequence", "gene", "drug_class"]].assign(
            reason="class 'Missing' / no Class record"),
        pd.DataFrame({"refSequence": not_in_anno, "gene": not_in_anno,
                      "drug_class": "NA", "reason": "not present in ResFinder_anno.tsv"}),
    ], ignore_index=True).drop_duplicates("refSequence")
    multi = class_map[class_map.annotated].groupby("refSequence").drug_class.nunique()
    in_obs = class_map.refSequence.isin(obs)
    qc = {
        "observed_references": int(len(obs)),
        "observed_references_annotated": int(obs.isin(ann_refs).sum()),
        "observed_references_unannotated": int(len(unmapped)),
        "references_with_multiple_classes": int((multi[multi.index.isin(obs)] > 1).sum()),
        "observed_genes": int(class_map.loc[in_obs, "gene"].nunique()),
        "observed_families": int(class_map.loc[in_obs, "family"].nunique()),
        "unparsed_allele_ids": int(class_map.loc[in_obs].drop_duplicates("refSequence")
                                   ["variant"].isna().sum()),
    }
    return qc, unmapped


def _kma_key(v: str) -> tuple[int, ...]:
    return tuple(int(p) if p.isdigit() else 0 for p in str(v).split("."))


def load_arg_hits(path: Path, runs: Iterable[str]) -> pd.DataFrame:
    """Load ARG hits for the given runs; keep the highest kma_version per run."""
    usecols = ["run_accession", "kma_version", "refSequence", "refSequence_length",
               "refCoveredPositions", "fragmentCountAln"]
    df = pd.read_csv(path, sep="\t", usecols=usecols,
                     dtype={"run_accession": "category", "kma_version": "category",
                            "refSequence": "category"})
    df = df[df.run_accession.isin(set(runs))].copy()
    for c in ("run_accession", "kma_version", "refSequence"):
        df[c] = df[c].astype(str)
    key = df.kma_version.map(_kma_key)
    best = df.assign(_k=key).groupby("run_accession")["_k"].transform("max")
    df = df[key == best].copy()
    df["coverage_frac"] = df.refCoveredPositions / df.refSequence_length
    return df.reset_index(drop=True)


def filter_hits(hits: pd.DataFrame, min_coverage_frac: float = 0.0) -> pd.DataFrame:
    """Keep ARG hits whose reference coverage fraction is >= ``min_coverage_frac``."""
    if min_coverage_frac <= 0:
        return hits
    return hits[hits.coverage_frac >= min_coverage_frac].copy()


def count_unique_per_class(hits: pd.DataFrame, class_map: pd.DataFrame,
                           samples: Iterable[str], unit: str = "gene",
                           sample_col: str = "run_accession") -> pd.DataFrame:
    """Count distinct AMR genes (in ``unit``) per sample and drug class.

    Returns a samples x classes integer table; extra columns ``ALL_ARGS``
    (distinct units across all classes, incl. unannotated) and ``UNANNOTATED``.
    Samples without any ARG hit are kept with zero counts.
    """
    if unit not in UNIT_COLUMN:
        raise ValueError(f"unit must be one of {list(UNIT_COLUMN)}")
    ucol = UNIT_COLUMN[unit]
    cm = class_map[["refSequence", "gene", "family", "drug_class", "annotated"]]
    m = hits[[sample_col, "refSequence"]].merge(cm, on="refSequence", how="left")
    m["annotated"] = m["annotated"].astype("boolean").fillna(False).astype(bool)
    m["gene"] = m["gene"].fillna(m["refSequence"])
    m["family"] = m["family"].fillna(m["refSequence"])
    ann = m[m.annotated].drop_duplicates([sample_col, "drug_class", ucol])
    per = ann.groupby([sample_col, "drug_class"]).size().unstack(fill_value=0)
    total = m.drop_duplicates([sample_col, ucol]).groupby(sample_col).size().rename("ALL_ARGS")
    un = (m[~m.annotated].drop_duplicates([sample_col, ucol])
          .groupby(sample_col).size().rename("UNANNOTATED"))
    out = per.join(total, how="outer").join(un, how="outer")
    out = out.reindex(list(samples)).fillna(0).astype(int)
    out.index.name = sample_col
    return out
