# AMR genes per drug class vs. microbiome alpha-diversity

Does a more diverse gut microbiome carry fewer or more distinct antimicrobial-resistance (AMR) genes per drug class? This project tests that question across **7,163 human stool metagenomes from 54 studies**.

## Hypotheses

- **H1 (diversity as barrier):** More diverse microbiomes have fewer distinct AMR genes per class (negative Spearman ρ).
- **H2 (dysbiosis enrichment):** Lower diversity goes with more AMR genes, mainly in diseased or antibiotic-exposed samples (negative Spearman ρ, strongest in non-controls).
- **H0:** No association.

Because H1 and H2 both predict a negative correlation, we also compare controls vs. non-controls (`results/subgroup_correlations.csv`) to tell them apart.

## Data

- **Martiny et al. 2022** (PLoS Biol 20(9):e3001792, Zenodo `10.5281/zenodo.6919377`): `ARG.tsv` (KMA counts vs. ResFinder), `diversity.tsv` (precomputed genus/phylum richness, Shannon, Simpson), and `ResFinder_anno.tsv` (drug class map).
- **Final cohort:** 36,224 stool runs → **7,163 samples** across 54 studies (1 sample has no ARG hits and is set to 0).
- Optional `rRNA.tsv` (6.4 GB) was **not** downloaded or used, so Chao1 and manual Shannon/richness re-computation were skipped.

## Methods

1. **Cohort filtering:** Keep cMD `stool` runs linked to Martiny, pick the run with the most trimmed fragments per sample, and keep one random sample per subject (`random_state=42`).
2. **AMR counts:** Count **distinct genes** per ResFinder drug class (allele ID without variant number or accession). Multi-class genes count toward each assigned class. Only classes present in ≥5% of samples are tested, plus `ALL_ARGS` (85 pairs total).
3. **Diversity:** Precomputed genus Shannon, richness, Gini–Simpson, and phylum Shannon and richness from `diversity.tsv`.
4. **Statistics:** Spearman ρ (with 95% CI, *p*, and BH-FDR *q*), plus partial Spearman (controlling for `log10` sequencing depth), random-effects meta-analysis (DerSimonian–Laird), jackknife, leave-one-study-out, median-split tests, control vs. non-control subgroup checks, and a family-level sensitivity run.

## Project structure

- `src/` — pipeline code (`download.py`, `inspect_data.py`, `cohort.py`, `annotation.py`, `diversity.py`, `analysis.py`, `plotting.py`, `report.py`, `main.py`)
- `data/` — downloaded raw and processed tables (gitignored)
- `results/` — generated CSV tables, `summary.md`, `versions.txt`, `run_config.json`, and `results/figures/` (heatmaps, scatter panels, forest plot, LOSO plot, boxplots)

## How to run

```bash
conda env create -f environment.yml && conda activate amr-alpha
# or: pip install -r requirements.txt

make download    
make inspect       
make run           
```

## Key results

Contrary to both H1 and H2, the association is **mostly positive**: more diverse samples tend to carry **more** distinct AMR genes per drug class.

- **Overall:** 82 / 85 tested metric × class pairs are significant (BH-FDR *q* ≤ 0.05). Top correlations:
  - `genus_richness` ~ Tetracycline: **ρ = 0.475**
  - `genus_richness` ~ `ALL_ARGS`: **ρ = 0.460**
  - `genus_richness` ~ Lincosamide: **ρ = 0.443**
  - `genus_richness` ~ Phenicol: **ρ = 0.380**
  - `genus_richness` ~ Pleuromutilin: **ρ = 0.372**
  - `genus_shannon` ~ Tetracycline: **ρ = 0.367**
- **Controlling for sequencing depth (partial Spearman):** 74 / 80 per-class pairs remain significant and mostly positive (top ρ = **0.408**, `genus_richness` ~ Tetracycline).
- **Within-study meta-analysis (*k* = 48 studies, *n* ≥ 20):** 66 / 80 pairs are significant and **all positive**. Classes that look negative when pooled (Fosfomycin, Beta_lactam, Quinolone, Rifampicin, Fluoroquinolone) turn positive or null within studies—so those negative signals come from between-study confounding.
- **Robustness:** Zero sign flips in sample-level leave-one-out and leave-one-study-out checks; median-split Mann–Whitney U tests confirm higher AMR counts in the high-diversity half.
- **H2 check:** The link is **stronger in controls than in non-controls** (`genus_richness` ~ Tetracycline: 0.502 vs. 0.381; `genus_shannon` ~ Tetracycline: 0.437 vs. 0.108). H2 is not supported.