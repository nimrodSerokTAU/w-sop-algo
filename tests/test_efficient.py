"""
Efficient wSoP (SPScore.compute_efficient_w_sp, pair i, j weighted by w_i * w_j) against a brute-force pairwise
computation, the naive wSoP and Ranwez's SoP.

The reference builds the induced pairwise alignment of every pair of sequences (columns where both
sequences are gapped are removed) and counts substitutions, gap positions and gap openings directly, in O(n^2 L).
Terminal gaps are scored like internal gaps.
"""
import random

import pytest

from helpers import EDGE_CASES, RANDOM_CASES, TOL, brute_force_components, random_alignment
from src.w_sop.sop.efficient import SPScore


def check_weighted_components(sp: SPScore, alignment: list[str], w: list[float], go_cost: float, ge_cost: float):
    subs, gap_e, gap_o = brute_force_components(sp, alignment, w)
    assert sum(sp.compute_w_sp_s_and_sp_ge(alignment, w)) == pytest.approx(subs + gap_e * ge_cost, abs=TOL)
    assert sp.compute_w_sp_gap_open(alignment, w) == pytest.approx(gap_o * go_cost, abs=TOL)
    assert sp.compute_efficient_w_sp(alignment, w) == pytest.approx(
        subs + gap_e * ge_cost + gap_o * go_cost, abs=TOL)


@pytest.mark.parametrize('alignment', EDGE_CASES)
def test_weighted_matches_brute_force_edge_cases(model, alignment):
    _, sp, go_cost, ge_cost, _ = model
    w = [0.5 + 0.25 * i for i in range(len(alignment))]
    check_weighted_components(sp, alignment, w, go_cost, ge_cost)


def test_weighted_matches_brute_force_random(model):
    _, sp, go_cost, ge_cost, _ = model
    rnd = random.Random(11)
    for _ in range(RANDOM_CASES):
        alignment = random_alignment(rnd)
        w = [rnd.random() * 2 for _ in alignment]
        check_weighted_components(sp, alignment, w, go_cost, ge_cost)


def test_weighted_with_unit_weights_equals_orig(model):
    orig, sp, _, _, _ = model
    rnd = random.Random(13)
    for _ in range(RANDOM_CASES):
        alignment = random_alignment(rnd)
        unit_w = [1] * len(alignment)
        assert sp.compute_efficient_w_sp(alignment, unit_w) == pytest.approx(
            orig.compute_orig_efficient_sp(alignment), abs=TOL)


def test_weighted_matches_existing_naive_implementation(model):
    _, sp, _, _, naive = model
    rnd = random.Random(17)
    for _ in range(RANDOM_CASES // 10):
        alignment = random_alignment(rnd)
        w = [rnd.random() * 2 for _ in alignment]
        assert sp.compute_efficient_w_sp(alignment, w) == pytest.approx(
            naive.compute_naive_sp_score(alignment, [w])[0], abs=TOL)


def test_weighted_scales_quadratically_with_weights(model):
    _, sp, _, _, _ = model
    rnd = random.Random(19)
    alpha = 3.7
    for _ in range(RANDOM_CASES // 10):
        alignment = random_alignment(rnd)
        w = [rnd.random() * 2 for _ in alignment]
        scaled_w = [alpha * x for x in w]
        assert sp.compute_efficient_w_sp(alignment, scaled_w) == pytest.approx(
            alpha ** 2 * sp.compute_efficient_w_sp(alignment, w), rel=1e-9, abs=TOL)


def test_efficient_empty_alignment(model):
    _, sp, _, _, _ = model
    assert sp.compute_efficient_w_sp([], []) == 0
