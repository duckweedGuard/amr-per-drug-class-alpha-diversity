"""Central configuration: paths, public data sources and analysis parameters.

All paths are relative to the repository root (resolved via ``pathlib``), so the
pipeline never depends on absolute, machine-specific locations.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path

REPO_ROOT: Path = Path(__file__).resolve().parents[1]

# --- Primary source: Martiny et al. 2022 curated resistome resource -------------
ZENODO_RECORD_ID = "6919377"
ZENODO_DOI = "10.5281/zenodo.6919377"
ZENODO_API_URL = f"https://zenodo.org/api/records/{ZENODO_RECORD_ID}"
ZENODO_CORE_FILES = ("metadata.tsv", "ARG.tsv", "diversity.tsv", "ResFinder_anno.tsv")
ZENODO_RRNA_FILE = "rRNA.tsv"  # 6.4 GB, optional (needed for Chao1 + manual validation)

# --- Cohort metadata: curatedMetagenomicData 3 sampleMetadata (pinned commit) ----
CMD_CURATION_COMMIT = "df280a3894f0b93f15f16045d83a9e626fd7fe34"
CMD_METADATA_URL = (
    "https://raw.githubusercontent.com/waldronlab/curatedMetagenomicDataCuration/"
    f"{CMD_CURATION_COMMIT}/inst/extdata/sampleMetadata.csv"
)
CMD_METADATA_FILE = "cmd_sampleMetadata.csv"
CMD_METADATA_SHA256 = "7838f706af06cb7e0bf86d73995afb7bc756f7c6fc9b42329df13a7bb3711108"


@dataclass
class Config:
    """Analysis parameters. Defaults are overridden from ``src/main.py``."""

    root: Path = REPO_ROOT
    random_state: int = 42
    body_site: str = "stool"              # cMD body_site used to define the cohort
    taxonomy_source: str = "precomputed"  # "precomputed" (diversity.tsv) or "rrna" (rRNA.tsv)
    min_coverage_frac: float = 0.0        # min refCoveredPositions/refSequence_length for an ARG hit
    gene_unit: str = "gene"               # "allele" | "gene" | "family"  (unit of 'distinct AMR gene')
    min_class_prevalence: float = 0.05    # test only classes detected in >= this fraction of samples
    one_sample_per_subject: bool = True   # avoid pseudo-replication of longitudinal cohorts
    exclude_antibiotic_users: bool = False
    fdr_alpha: float = 0.05
    min_abs_rho: float = 0.1              # threshold for a 'practically relevant' effect
    top_n_pairs: int = 5
    min_study_n: int = 20                 # min samples per study for per-study / meta-analysis
    rrna_chunksize: int = 2_000_000

    @property
    def raw_dir(self) -> Path:
        return self.root / "data" / "raw"

    @property
    def processed_dir(self) -> Path:
        return self.root / "data" / "processed"

    @property
    def results_dir(self) -> Path:
        return self.root / "results"

    @property
    def figures_dir(self) -> Path:
        return self.root / "results" / "figures"

    def ensure_dirs(self) -> None:
        """Create all output directories if they do not exist."""
        for d in (self.raw_dir, self.processed_dir, self.results_dir, self.figures_dir):
            d.mkdir(parents=True, exist_ok=True)

    def to_dict(self) -> dict:
        """JSON-serialisable representation (for results/run_config.json)."""
        d = asdict(self)
        d["root"] = str(self.root)
        return d
