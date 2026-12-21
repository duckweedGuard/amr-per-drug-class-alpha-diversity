# AMR genes per drug class vs. microbiome alpha-diversity - auto-generated summary

_Every number below was produced by `python -m src.main` from the downloaded public data. Do not edit by hand; re-run the pipeline instead._

## 1. Data

- Primary: Martiny et al. 2022 curated resistome resource, Zenodo DOI 10.5281/zenodo.6919377 (ARG.tsv, diversity.tsv, ResFinder_anno.tsv, metadata.tsv; CC-BY-4.0).
- Cohort definition: curatedMetagenomicData 3 sampleMetadata (https://raw.githubusercontent.com/waldronlab/curatedMetagenomicDataCuration/df280a3894f0b93f15f16045d83a9e626fd7fe34/inst/extdata/sampleMetadata.csv).
- Body site: `stool`; taxonomy source: `precomputed`; distinct-gene unit: `gene`; min ARG coverage fraction: 0.0; one sample per subject: True.

### Sample flow

| step | n_runs | n_samples |
|---|---|---|
| cMD runs with body_site == 'stool' | 36224 | 16499 |
| drop runs linked to >1 cMD sample | 36170 | 16429 |
| run present in Martiny metadata.tsv | 24358 | 11109 |
| run has genus diversity in diversity.tsv | 24304 | 11084 |
| one run per sample (max trimmed fragments) | 11084 | 11084 |
| one sample per subject (random_state=42) | 7163 | 7163 |

Final cohort: **7,163 samples** from **54 studies**; 1 samples had no ARG hit (all counts = 0).

Martiny `host` label of the final cohort:

| host | count |
|---|---|
| Homo sapiens | 4741 |
| gut metagenome | 1009 |
| metagenomes | 939 |
| metagenome | 432 |
| Bacteria | 42 |

## 2. ARG annotation (ResFinder classes from the dataset)

| quantity | value |
|---|---|
| observed_references | 1873 |
| observed_references_annotated | 1823 |
| observed_references_unannotated | 50 |
| references_with_multiple_classes | 111 |
| observed_genes | 1400 |
| observed_families | 525 |
| unparsed_allele_ids | 0 |
| runs_with_ARG_vs_diversity_kma_mismatch | 74 |
| hits_before_coverage_filter | 334491 |
| hits_after_coverage_filter | 334491 |

Class prevalence (fraction of samples with >=1 distinct gene); `tested` = included in correlation analysis (prevalence >= 0.05):

| drug_class | prevalence | mean_distinct_genes | max_distinct_genes | tested |
|---|---|---|---|---|
| ALL_ARGS | 1 | 30.8 | 114 | True |
| Tetracycline | 0.998 | 12.3 | 30 | True |
| Macrolide | 0.989 | 4.64 | 14 | True |
| Aminoglycoside | 0.981 | 4.37 | 22 | True |
| Lincosamide | 0.981 | 4.64 | 15 | True |
| Streptogramin_B | 0.974 | 3.27 | 10 | True |
| Phenicol | 0.96 | 2.71 | 11 | True |
| UNANNOTATED | 0.89 | 2.91 | 12 | False |
| Streptogramin_A | 0.884 | 1.19 | 7 | True |
| Pleuromutilin | 0.847 | 1.06 | 4 | True |
| Oxazolidinone | 0.837 | 0.935 | 4 | True |
| Beta_lactam | 0.721 | 1.98 | 51 | True |
| Folate_pathway_antagonist | 0.473 | 0.832 | 10 | True |
| Fluoroquinolone | 0.44 | 0.451 | 2 | True |
| Rifampicin | 0.439 | 0.439 | 1 | True |
| Glycopeptide | 0.307 | 0.398 | 5 | True |
| Quinolone | 0.293 | 0.539 | 12 | True |
| Fosfomycin | 0.205 | 0.317 | 6 | True |
| Steroid_antibacterial | 0.0479 | 0.0577 | 2 | False |
| Polymyxin | 0.0114 | 0.0116 | 2 | False |

## 3. Alpha-diversity

Metrics tested: genus_shannon, genus_richness, genus_gini_simpson, phylum_shannon, phylum_richness.

Spearman correlation between diversity metrics and sequencing depth (log10 trimmed fragments):

| variable | rho_vs_depth | p_value |
|---|---|---|
| genus_shannon | -0.0848 | 6.52e-13 |
| genus_richness | 0.671 | 0 |
| genus_gini_simpson | -0.0551 | 3.08e-06 |
| phylum_shannon | -0.152 | 2.64e-38 |
| phylum_richness | 0.55 | 0 |
| ALL_ARGS | 0.416 | 7.1e-298 |

Precomputed values from diversity.tsv were used (Chao1 and manual validation require `--taxonomy-source rrna`).

## 4. Spearman correlations (BH-FDR over all pairs)

Full table: `results/correlation_table.csv` (85 rows). Significant pairs (q <= 0.05): 82.

![heatmap](figures/heatmap_spearman.png)

Top 25 pairs by q-value:

| diversity_metric | drug_class | n | rho | ci_low | ci_high | p_value | q_value | significant |
|---|---|---|---|---|---|---|---|---|
| genus_richness | Tetracycline | 7163 | 0.475 | 0.457 | 0.494 | 0 | 0 | True |
| genus_richness | ALL_ARGS | 7163 | 0.46 | 0.44 | 0.478 | 0 | 0 | True |
| genus_richness | Lincosamide | 7163 | 0.443 | 0.424 | 0.462 | 0 | 0 | True |
| genus_richness | Phenicol | 7163 | 0.38 | 0.359 | 0.4 | 2.16e-244 | 4.59e-243 | True |
| genus_richness | Pleuromutilin | 7163 | 0.372 | 0.352 | 0.393 | 2.76e-234 | 4.69e-233 | True |
| genus_shannon | Tetracycline | 7163 | 0.367 | 0.346 | 0.387 | 6.66e-227 | 9.44e-226 | True |
| phylum_richness | Tetracycline | 7163 | 0.363 | 0.342 | 0.384 | 2.03e-222 | 2.47e-221 | True |
| phylum_richness | Lincosamide | 7163 | 0.361 | 0.34 | 0.381 | 7.38e-219 | 7.84e-218 | True |
| genus_gini_simpson | Tetracycline | 7163 | 0.357 | 0.336 | 0.378 | 1.38e-214 | 1.3e-213 | True |
| phylum_richness | ALL_ARGS | 7163 | 0.34 | 0.319 | 0.361 | 2.39e-193 | 2.03e-192 | True |
| genus_richness | Oxazolidinone | 7163 | 0.322 | 0.3 | 0.343 | 5.31e-172 | 4.1e-171 | True |
| phylum_richness | Pleuromutilin | 7163 | 0.307 | 0.286 | 0.329 | 1.32e-156 | 9.38e-156 | True |
| phylum_richness | Phenicol | 7163 | 0.299 | 0.278 | 0.321 | 2.95e-148 | 1.93e-147 | True |
| genus_richness | Aminoglycoside | 7163 | 0.29 | 0.268 | 0.312 | 3.8e-139 | 2.31e-138 | True |
| genus_richness | Streptogramin_A | 7163 | 0.284 | 0.262 | 0.306 | 4.92e-133 | 2.79e-132 | True |
| genus_richness | Streptogramin_B | 7163 | 0.282 | 0.26 | 0.304 | 4.86e-131 | 2.58e-130 | True |
| phylum_richness | Oxazolidinone | 7163 | 0.25 | 0.227 | 0.272 | 1.84e-102 | 9.22e-102 | True |
| genus_richness | Glycopeptide | 7163 | 0.249 | 0.227 | 0.271 | 9.41e-102 | 4.45e-101 | True |
| genus_shannon | Lincosamide | 7163 | 0.235 | 0.212 | 0.258 | 1.51e-90 | 6.75e-90 | True |
| genus_shannon | ALL_ARGS | 7163 | 0.234 | 0.212 | 0.257 | 7.62e-90 | 3.24e-89 | True |
| phylum_richness | Streptogramin_A | 7163 | 0.234 | 0.211 | 0.256 | 2.1e-89 | 8.48e-89 | True |
| genus_shannon | Glycopeptide | 7163 | 0.234 | 0.211 | 0.256 | 2.42e-89 | 9.36e-89 | True |
| phylum_richness | Glycopeptide | 7163 | 0.229 | 0.207 | 0.252 | 3.03e-86 | 1.12e-85 | True |
| genus_gini_simpson | Lincosamide | 7163 | 0.225 | 0.202 | 0.247 | 1.03e-82 | 3.64e-82 | True |
| genus_gini_simpson | ALL_ARGS | 7163 | 0.225 | 0.202 | 0.247 | 1.23e-82 | 4.19e-82 | True |

### Depth-adjusted partial Spearman (covariate: log10 trimmed fragments)

![heatmap](figures/heatmap_partial_spearman.png)

| diversity_metric | drug_class | n | rho | p_value | q_value | significant |
|---|---|---|---|---|---|---|
| genus_richness | Tetracycline | 7163 | 0.408 | 9.57e-285 | 8.13e-283 | True |
| genus_shannon | Tetracycline | 7163 | 0.407 | 2.21e-284 | 9.39e-283 | True |
| genus_gini_simpson | Tetracycline | 7163 | 0.388 | 4.89e-256 | 1.39e-254 | True |
| genus_shannon | ALL_ARGS | 7163 | 0.297 | 3.18e-146 | 6.75e-145 | True |
| genus_shannon | Lincosamide | 7163 | 0.297 | 6.51e-146 | 1.11e-144 | True |
| genus_richness | Phenicol | 7163 | 0.282 | 5.77e-131 | 8.17e-130 | True |
| genus_gini_simpson | ALL_ARGS | 7163 | 0.273 | 2.65e-122 | 3.22e-121 | True |
| genus_gini_simpson | Lincosamide | 7163 | 0.272 | 1.94e-121 | 2.06e-120 | True |
| genus_richness | ALL_ARGS | 7163 | 0.268 | 1.29e-117 | 1.22e-116 | True |
| phylum_richness | Tetracycline | 7163 | 0.264 | 3.33e-114 | 2.83e-113 | True |
| genus_richness | Glycopeptide | 7163 | 0.26 | 1.45e-110 | 1.12e-109 | True |
| genus_richness | Pleuromutilin | 7163 | 0.257 | 1.32e-108 | 9.36e-108 | True |
| genus_shannon | Phenicol | 7163 | 0.253 | 1.27e-104 | 8.31e-104 | True |
| genus_richness | Lincosamide | 7163 | 0.248 | 3.98e-101 | 2.42e-100 | True |
| genus_shannon | Glycopeptide | 7163 | 0.243 | 2.04e-96 | 1.16e-95 | True |
| genus_richness | Fosfomycin | 7163 | -0.242 | 7.85e-96 | 4.17e-95 | True |
| genus_shannon | Oxazolidinone | 7163 | 0.242 | 9.48e-96 | 4.74e-95 | True |
| genus_gini_simpson | Oxazolidinone | 7163 | 0.238 | 8.73e-93 | 4.12e-92 | True |
| genus_gini_simpson | Phenicol | 7163 | 0.236 | 1.35e-91 | 6.04e-91 | True |
| genus_shannon | Pleuromutilin | 7163 | 0.234 | 1.01e-89 | 4.3e-89 | True |
| genus_richness | Oxazolidinone | 7163 | 0.227 | 4.74e-84 | 1.92e-83 | True |
| genus_gini_simpson | Pleuromutilin | 7163 | 0.222 | 1.39e-80 | 5.39e-80 | True |
| phylum_richness | Glycopeptide | 7163 | 0.219 | 1.04e-78 | 3.75e-78 | True |
| genus_shannon | Fosfomycin | 7163 | -0.219 | 1.06e-78 | 3.75e-78 | True |
| genus_gini_simpson | Glycopeptide | 7163 | 0.212 | 7.29e-74 | 2.48e-73 | True |

### Within-study random-effects meta-analysis (studies with n >= 20)

| diversity_metric | drug_class | k | rho_pooled | ci_low | ci_high | I2 | p_value | q_value |
|---|---|---|---|---|---|---|---|---|
| genus_shannon | Glycopeptide | 48 | 0.223 | 0.197 | 0.249 | 0.104 | 6.65e-59 | 5.66e-57 |
| genus_gini_simpson | Glycopeptide | 48 | 0.182 | 0.151 | 0.213 | 0.256 | 6.57e-30 | 2.79e-28 |
| genus_richness | ALL_ARGS | 48 | 0.378 | 0.313 | 0.44 | 0.874 | 9.62e-26 | 2.73e-24 |
| genus_shannon | ALL_ARGS | 48 | 0.284 | 0.232 | 0.334 | 0.761 | 1.27e-24 | 2.69e-23 |
| genus_richness | Streptogramin_A | 48 | 0.211 | 0.171 | 0.251 | 0.546 | 6.15e-24 | 1.04e-22 |
| genus_gini_simpson | ALL_ARGS | 48 | 0.261 | 0.211 | 0.31 | 0.735 | 9.95e-23 | 1.41e-21 |
| genus_richness | Phenicol | 48 | 0.292 | 0.235 | 0.348 | 0.813 | 2.46e-21 | 2.98e-20 |
| genus_shannon | Aminoglycoside | 48 | 0.209 | 0.166 | 0.251 | 0.598 | 4.77e-21 | 5.07e-20 |
| genus_richness | Glycopeptide | 48 | 0.196 | 0.155 | 0.236 | 0.559 | 3.04e-20 | 2.87e-19 |
| genus_gini_simpson | Aminoglycoside | 48 | 0.193 | 0.153 | 0.233 | 0.551 | 5.01e-20 | 4.26e-19 |
| genus_richness | Lincosamide | 48 | 0.296 | 0.235 | 0.355 | 0.834 | 8.16e-20 | 6.31e-19 |
| genus_shannon | Tetracycline | 48 | 0.293 | 0.232 | 0.352 | 0.832 | 1.4e-19 | 9.92e-19 |
| genus_richness | Tetracycline | 48 | 0.365 | 0.29 | 0.436 | 0.904 | 4.98e-19 | 3.26e-18 |
| genus_shannon | Phenicol | 48 | 0.251 | 0.198 | 0.304 | 0.768 | 6e-19 | 3.64e-18 |
| genus_gini_simpson | Tetracycline | 48 | 0.268 | 0.209 | 0.324 | 0.811 | 4.63e-18 | 2.62e-17 |
| genus_gini_simpson | Phenicol | 48 | 0.229 | 0.178 | 0.279 | 0.737 | 1.46e-17 | 7.77e-17 |
| genus_richness | Pleuromutilin | 48 | 0.223 | 0.17 | 0.275 | 0.76 | 1.46e-15 | 7.28e-15 |
| phylum_shannon | Glycopeptide | 48 | 0.133 | 0.1 | 0.165 | 0.301 | 2.23e-15 | 1.05e-14 |
| genus_richness | Aminoglycoside | 48 | 0.229 | 0.173 | 0.283 | 0.78 | 3.14e-15 | 1.4e-14 |
| phylum_richness | Streptogramin_A | 48 | 0.159 | 0.12 | 0.198 | 0.508 | 3.6e-15 | 1.53e-14 |
| genus_gini_simpson | Lincosamide | 48 | 0.2 | 0.151 | 0.249 | 0.711 | 8.78e-15 | 3.55e-14 |
| genus_richness | Oxazolidinone | 48 | 0.226 | 0.17 | 0.28 | 0.782 | 1.11e-14 | 4.29e-14 |
| phylum_richness | Lincosamide | 48 | 0.228 | 0.171 | 0.283 | 0.789 | 1.35e-14 | 5e-14 |
| genus_shannon | Lincosamide | 48 | 0.22 | 0.164 | 0.273 | 0.774 | 2.1e-14 | 7.42e-14 |
| phylum_richness | Glycopeptide | 48 | 0.157 | 0.117 | 0.196 | 0.525 | 2.7e-14 | 9.18e-14 |

## 5. Top pairs, median split and robustness

Top pairs (BH-significant, largest |rho|): `Tetracycline ~ genus_richness`, `Lincosamide ~ genus_richness`, `Phenicol ~ genus_richness`, `Pleuromutilin ~ genus_richness`, `Tetracycline ~ genus_shannon`

![scatter](figures/scatter_top_pairs_panel.png)

### Median-split Mann-Whitney tests (significant, by |rank-biserial|, first 25)

| diversity_metric | drug_class | median_low | median_high | mean_low | mean_high | rank_biserial | q_value |
|---|---|---|---|---|---|---|---|
| genus_richness | ALL_ARGS | 27 | 33 | 27.4 | 34.3 | 0.415 | 8.2e-202 |
| genus_richness | Tetracycline | 11 | 14 | 10.9 | 13.6 | 0.414 | 4.63e-202 |
| genus_richness | Lincosamide | 4 | 5 | 3.91 | 5.37 | 0.398 | 6.1e-191 |
| genus_gini_simpson | Tetracycline | 12 | 13 | 11.1 | 13.4 | 0.344 | 1.94e-140 |
| genus_shannon | Tetracycline | 12 | 13 | 11.1 | 13.4 | 0.337 | 1.35e-134 |
| phylum_richness | Tetracycline | 12 | 13 | 11.1 | 13.4 | 0.336 | 3.75e-134 |
| genus_richness | Phenicol | 2 | 3 | 2.31 | 3.11 | 0.327 | 9.99e-132 |
| phylum_richness | Lincosamide | 4 | 5 | 4.04 | 5.25 | 0.325 | 4.68e-128 |
| phylum_richness | ALL_ARGS | 28 | 32 | 28.1 | 33.5 | 0.312 | 3.82e-115 |
| genus_richness | Pleuromutilin | 1 | 1 | 0.876 | 1.24 | 0.28 | 1.46e-130 |
| phylum_richness | Phenicol | 2 | 3 | 2.39 | 3.03 | 0.263 | 1.06e-85 |
| genus_richness | Streptogramin_B | 3 | 4 | 2.94 | 3.61 | 0.258 | 1.56e-82 |
| genus_richness | Aminoglycoside | 3 | 4 | 3.8 | 4.93 | 0.252 | 7.16e-77 |
| genus_richness | Streptogramin_A | 1 | 1 | 1.02 | 1.36 | 0.235 | 8.7e-90 |
| phylum_richness | Pleuromutilin | 1 | 1 | 0.908 | 1.21 | 0.232 | 3.19e-90 |
| genus_richness | Oxazolidinone | 1 | 1 | 0.812 | 1.06 | 0.217 | 1.4e-94 |
| genus_gini_simpson | Lincosamide | 4 | 5 | 4.27 | 5.01 | 0.205 | 9.07e-52 |
| genus_shannon | Lincosamide | 4 | 5 | 4.27 | 5 | 0.205 | 9.55e-52 |
| phylum_richness | Streptogramin_B | 3 | 4 | 3.01 | 3.54 | 0.201 | 9.04e-51 |
| genus_gini_simpson | ALL_ARGS | 28 | 31 | 29.3 | 32.3 | 0.199 | 8.31e-48 |
| genus_shannon | ALL_ARGS | 28 | 31 | 29.3 | 32.3 | 0.198 | 3.36e-47 |
| genus_gini_simpson | Phenicol | 2 | 3 | 2.48 | 2.94 | 0.194 | 2.61e-47 |
| phylum_richness | Streptogramin_A | 1 | 1 | 1.05 | 1.34 | 0.192 | 3.32e-60 |
| genus_shannon | Glycopeptide | 0 | 0 | 0.269 | 0.528 | 0.184 | 5.41e-62 |
| genus_richness | Glycopeptide | 0 | 0 | 0.271 | 0.527 | 0.182 | 1.8e-60 |

### Leave-one-out (sample-level exact jackknife)

| diversity_metric | drug_class | n | rho_full | p_full | rho_loo_min | rho_loo_max | p_loo_max | bh_critical_p | n_sign_flips | n_loo_not_significant | survives |
|---|---|---|---|---|---|---|---|---|---|---|---|
| genus_richness | Tetracycline | 7163 | 0.475 | 0 | 0.475 | 0.476 | 0 | 0.0323 | 0 | 0 | True |
| genus_richness | Lincosamide | 7163 | 0.443 | 0 | 0.443 | 0.444 | 0 | 0.0323 | 0 | 0 | True |
| genus_richness | Phenicol | 7163 | 0.38 | 2.16e-244 | 0.379 | 0.38 | 5.38e-244 | 0.0323 | 0 | 0 | True |
| genus_richness | Pleuromutilin | 7163 | 0.372 | 2.76e-234 | 0.372 | 0.373 | 7.73e-234 | 0.0323 | 0 | 0 | True |
| genus_shannon | Tetracycline | 7163 | 0.367 | 6.66e-227 | 0.366 | 0.367 | 1.6e-226 | 0.0323 | 0 | 0 | True |

### Leave-one-study-out

| diversity_metric | drug_class | rho_full | rho_min | rho_max | p_max | n_studies | n_sign_flips | bh_critical_p | survives |
|---|---|---|---|---|---|---|---|---|---|
| genus_richness | Lincosamide | 0.443 | 0.385 | 0.46 | 2.03e-225 | 54 | 0 | 0.0323 | True |
| genus_richness | Phenicol | 0.38 | 0.304 | 0.412 | 1.07e-136 | 54 | 0 | 0.0323 | True |
| genus_richness | Pleuromutilin | 0.372 | 0.325 | 0.389 | 4.5e-157 | 54 | 0 | 0.0323 | True |
| genus_richness | Tetracycline | 0.475 | 0.364 | 0.506 | 7.06e-200 | 54 | 0 | 0.0323 | True |
| genus_shannon | Tetracycline | 0.367 | 0.23 | 0.41 | 6.5e-78 | 54 | 0 | 0.0323 | True |

![loso](figures/leave_one_study_out.png)

### Controls vs. non-controls (H2 check), top pairs

| control_status | diversity_metric | drug_class | n | rho | p_value | q_value |
|---|---|---|---|---|---|---|
| control | genus_richness | Tetracycline | 5575 | 0.502 | 0 | 0 |
| control | genus_richness | Lincosamide | 5575 | 0.447 | 9.48e-273 | 2.69e-271 |
| control | genus_shannon | Tetracycline | 5575 | 0.437 | 1.25e-258 | 2.65e-257 |
| control | genus_richness | Phenicol | 5575 | 0.386 | 1.94e-197 | 2.75e-196 |
| control | genus_richness | Pleuromutilin | 5575 | 0.381 | 4.73e-192 | 5.03e-191 |
| non-control | genus_richness | Lincosamide | 1588 | 0.445 | 4.98e-78 | 2.12e-76 |
| non-control | genus_richness | Tetracycline | 1588 | 0.381 | 4.2e-56 | 1.19e-54 |
| non-control | genus_richness | Phenicol | 1588 | 0.362 | 2.24e-50 | 3.81e-49 |
| non-control | genus_richness | Pleuromutilin | 1588 | 0.348 | 2.15e-46 | 2.28e-45 |
| non-control | genus_shannon | Tetracycline | 1588 | 0.108 | 1.53e-05 | 4.05e-05 |

## 6. Interpretation (rule-based, from the tables above)

- Pooled Spearman (per-class pairs, excl. ALL_ARGS): 77/80 BH-significant (24 negative, 53 positive); with |rho| >= 0.1: 47 (8 negative, 39 positive).
- Depth-adjusted partial Spearman: 74/80 significant (25 neg, 49 pos); |rho| >= 0.1: 54 (16 neg, 38 pos).
- Within-study random-effects meta-analysis: 66/80 significant (0 neg, 66 pos); |pooled rho| >= 0.1: 47 (0 neg, 47 pos).
- Predominant direction of practically relevant associations: {'pooled': 'positive', 'depth-adjusted': 'positive', 'within-study meta': 'positive'}.

**Positive association predominates** - this contradicts both H1 and H2: more diverse communities carry MORE distinct AMR genes per class (consistent with a 'diversity as reservoir / more hosts, more genes' view). The direction is consistent across pooled, depth-adjusted and within-study analyses.

Hypothesis note: as worded, H1 and H2 both predict a negative diversity-AMR correlation. H2 additionally implies that the association is driven by dysbiotic (e.g. disease/antibiotic) samples; compare the control vs non-control rows above.

## 7. Limitations

- Cross-sectional, observational data pooled across studies with different protocols; correlations are not causal.
- Detected distinct ARGs and detected genera both increase with sequencing depth; compare raw vs depth-adjusted results.
- Taxonomy comes from KMA mapping of reads to SILVA rRNA (genus level), not MetaPhlAn; rRNA copy-number variation and eukaryotic rRNA reads (diet, fungi) are included as in the resource.
- ResFinder covers acquired ARGs only (no chromosomal point mutations, few intrinsic efflux genes); 'Multidrug' is not a ResFinder class. Multi-class genes count towards each class.
- KMA read counts are fractional; Chao1 uses integerised counts.
- Gene/family units are derived from ResFinder identifiers (family = name heuristic).
- Runs without any ARG hit are treated as zero counts.

## 8. Reproducibility

```
python 3.12.16 (Linux-6.8.0-65-generic-x86_64-with-glibc2.41)
numpy 2.5.5
pandas 3.1.2
scipy 1.18.1
matplotlib 3.11.2
seaborn 0.13.2
statsmodels 0.15.0
requests 2.34.2
```

Run configuration: `results/run_config.json`.
