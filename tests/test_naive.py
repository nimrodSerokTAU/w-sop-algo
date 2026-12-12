"""
Naive wSoP (NaiveSPScore), total and per column, against a brute-force pairwise computation and against the other
implementations.

The reference builds the induced pairwise alignment of every pair of sequences (columns where both
sequences are gapped are removed) and counts substitutions, gap positions and gap openings directly, in O(n^2 L).
Terminal gaps are scored like internal gaps.
"""
import random

import pytest

from helpers import EDGE_CASES, RANDOM_CASES, TOL, brute_force_components, random_alignment
from src.w_sop.sop.naive import NaiveSPScore


def check_naive_components(naive: NaiveSPScore, alignment: list[str], w: list[float], go_cost: float, ge_cost: float):
    subs, gap_e, gap_o = brute_force_components(naive, alignment, w)
    assert naive.compute_naive_sp_score(alignment, [w])[0] == pytest.approx(
        subs + gap_e * ge_cost + gap_o * go_cost, abs=TOL)
    col_subs, col_gap_o, col_gap_e = naive.compute_naive_sp_score_per_col(alignment, w)
    assert sum(col_subs) == pytest.approx(subs, abs=TOL)
    assert sum(col_gap_e) == pytest.approx(gap_e * ge_cost, abs=TOL)
    assert sum(col_gap_o) == pytest.approx(gap_o * go_cost, abs=TOL)


@pytest.mark.parametrize('alignment', EDGE_CASES)
def test_naive_matches_brute_force_edge_cases(model, alignment):
    _, _, go_cost, ge_cost, naive = model
    w = [0.5 + 0.25 * i for i in range(len(alignment))]
    check_naive_components(naive, alignment, w, go_cost, ge_cost)


def test_naive_matches_brute_force_random(model):
    _, _, go_cost, ge_cost, naive = model
    rnd = random.Random(23)
    for _ in range(RANDOM_CASES // 10):
        alignment = random_alignment(rnd)
        w = [rnd.random() * 2 for _ in alignment]
        check_naive_components(naive, alignment, w, go_cost, ge_cost)


@pytest.mark.parametrize('alignment', [
    ['--A', '-CA'],  # gap shared by the pair before the first kept column
    ['A--C', '---C', 'AR-C'],  # gap opening after an all-gap column
])
def test_naive_per_col_gap_opening_after_shared_gaps(model, alignment):
    _, _, go_cost, ge_cost, naive = model
    w = [2.0, 3.0, 5.0][:len(alignment)]
    check_naive_components(naive, alignment, w, go_cost, ge_cost)


def test_naive_per_col_subs_matches_efficient_per_col(model):
    _, sp, _, _, naive = model
    rnd = random.Random(29)
    for _ in range(RANDOM_CASES // 10):
        alignment = random_alignment(rnd)
        w = [rnd.random() * 2 for _ in alignment]
        col_subs, _, col_gap_e = naive.compute_naive_sp_score_per_col(alignment, w)
        expected = [s + e for s, e in zip(col_subs, col_gap_e)]
        assert sp.compute_w_sp_s_and_sp_ge(alignment, w) == pytest.approx(expected, abs=TOL)


def test_naive_with_several_weight_options_equals_one_option_at_a_time(model):
    _, _, _, _, naive = model
    rnd = random.Random(31)
    for _ in range(RANDOM_CASES // 10):
        alignment = random_alignment(rnd)
        options = [[rnd.random() * 2 for _ in alignment] for _ in range(3)]
        expected = [naive.compute_naive_sp_score(alignment, [w])[0] for w in options]
        assert naive.compute_naive_sp_score(alignment, options) == pytest.approx(expected, abs=TOL)


def test_naive_default_weights_equal_orig(model):
    orig, _, _, _, naive = model
    rnd = random.Random(37)
    for _ in range(RANDOM_CASES // 10):
        alignment = random_alignment(rnd)
        assert naive.compute_naive_sp_score(alignment)[0] == pytest.approx(orig.compute_orig_efficient_sp(alignment),
                                                                           abs=TOL)


def test_naive_empty_alignment(model):
    _, _, _, _, naive = model
    assert naive.compute_naive_sp_score([], [[], []]) == [0, 0]
