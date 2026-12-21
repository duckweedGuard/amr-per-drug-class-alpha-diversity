"""Unit tests for diversity formulas, statistics helpers and ARG id parsing."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats

from src import analysis, annotation, diversity


def test_shannon_uniform():
    assert diversity.shannon([5, 5, 5, 5]) == pytest.approx(np.log(4))


def test_shannon_single_taxon_and_zeros():
    assert diversity.shannon([0, 7, 0]) == pytest.approx(0.0)
    assert np.isnan(diversity.shannon([0, 0]))


def test_gini_simpson():
    assert diversity.gini_simpson([1, 1, 1, 1]) == pytest.approx(0.75)
    assert diversity.gini_simpson_unbiased([2, 2]) == pytest.approx(1 - 4 / 12)


def test_richness_ignores_zero_and_nan():
    assert diversity.observed_richness([0, 1, 2.5, np.nan, 0.1]) == 3


def test_chao1_known_value():
    # F1 = 2, F2 = 1, S_obs = 4 -> 4 + 2*1/(2*2) = 4.5
    assert diversity.chao1([1, 1, 2, 3]) == pytest.approx(4.5)


def test_chao1_no_singletons_equals_sobs():
    assert diversity.chao1([2, 3, 4]) == pytest.approx(3)


def test_chao1_fractional_counts_rule():
    # [0.3, 1.4, 2.6] -> [1, 1, 3]: F1 = 2, F2 = 0 -> 3 + 2*1/2 = 4
    assert diversity.chao1([0.3, 1.4, 2.6]) == pytest.approx(4.0)


def test_alpha_table_aggregates_duplicates():
    df = pd.DataFrame({"s": ["a", "a", "a", "b"], "t": ["x", "x", "y", "x"], "c": [1, 1, 2, 5]})
    out = diversity.alpha_diversity_table(df, "s", "t", "c")
    assert out.loc["a", "richness"] == 2
    assert out.loc["a", "shannon"] == pytest.approx(np.log(2))
    assert out.loc["b", "shannon"] == pytest.approx(0.0)


def test_jackknife_matches_bruteforce_with_ties():
    rng = np.random.default_rng(0)
    x = rng.integers(0, 5, 60).astype(float)
    y = x + rng.integers(0, 4, 60)
    r_fast, p_fast = analysis.jackknife_spearman(x, y, block=7)
    for i in range(60):
        m = np.arange(60) != i
        r, p = stats.spearmanr(x[m], y[m])
        assert r_fast[i] == pytest.approx(r, abs=1e-10)
        assert p_fast[i] == pytest.approx(p, rel=1e-6)


def test_partial_spearman_independent_covariate():
    rng = np.random.default_rng(1)
    x = rng.normal(size=500)
    y = x + rng.normal(size=500)
    z = rng.normal(size=500)
    r_p, _, _ = analysis.partial_spearman(x, y, z)
    r, _ = stats.spearmanr(x, y)
    assert r_p == pytest.approx(r, abs=0.02)


def test_partial_spearman_removes_confounder():
    rng = np.random.default_rng(2)
    z = rng.normal(size=2000)
    x = z + 0.3 * rng.normal(size=2000)
    y = z + 0.3 * rng.normal(size=2000)
    r_p, _, _ = analysis.partial_spearman(x, y, z)
    assert abs(r_p) < 0.1


def test_bh_matches_manual():
    p = np.array([0.01, 0.04, 0.03, 0.5])
    q = analysis.bh_adjust(p)
    assert q == pytest.approx([0.04, 0.0533333, 0.0533333, 0.5], rel=1e-4)


def test_parse_allele_ids():
    assert annotation.parse_allele_id("aac(3)-VIa_2_NC_009838")[1] == "aac(3)-VIa"
    assert annotation.parse_allele_id("aph(6)-Id_5_18676889")[1] == "aph(6)-Id"
    assert annotation.parse_allele_id("kmr_1_ENA_ACB88605")[1] == "kmr"
    assert annotation.parse_allele_id("weird")[1] == "weird"


def test_gene_family_heuristic():
    assert annotation.gene_family("blaTEM-1B") == "blaTEM"
    assert annotation.gene_family("blaCTX-M-15") == "blaCTX-M"
    assert annotation.gene_family("qnrB59") == "qnrB"
    assert annotation.gene_family("tet(M)") == "tet(M)"


def test_count_unique_per_class_multiclass_and_zero_samples():
    cmap = pd.DataFrame({
        "refSequence": ["erm(B)_1_A", "erm(B)_1_A", "erm(B)_2_B", "tet(M)_1_C", "x_1_D"],
        "gene": ["erm(B)", "erm(B)", "erm(B)", "tet(M)", "x"],
        "family": ["erm(B)", "erm(B)", "erm(B)", "tet(M)", "x"],
        "drug_class": ["Macrolide", "Lincosamide", "Macrolide", "Tetracycline", "Missing"],
        "annotated": [True, True, True, True, False]})
    hits = pd.DataFrame({"run_accession": ["r1", "r1", "r1", "r1"],
                         "refSequence": ["erm(B)_1_A", "erm(B)_2_B", "tet(M)_1_C", "x_1_D"]})
    g = annotation.count_unique_per_class(hits, cmap, ["r1", "r2"], unit="gene")
    assert g.loc["r1", "Macrolide"] == 1 and g.loc["r1", "Lincosamide"] == 1
    assert g.loc["r1", "ALL_ARGS"] == 3 and g.loc["r1", "UNANNOTATED"] == 1
    assert g.loc["r2"].sum() == 0
    al = annotation.count_unique_per_class(hits, cmap, ["r1"], unit="allele")
    assert al.loc["r1", "Macrolide"] == 2
