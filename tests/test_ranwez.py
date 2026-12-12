"""
Ranwez's linear-time unweighted SoP (OrigSPScore.compute_orig_efficient_sp) against a brute-force pairwise
computation.

The reference builds the induced pairwise alignment of every pair of sequences (columns where both
sequences are gapped are removed) and counts substitutions, gap positions and gap openings directly, in O(n^2 L).
Terminal gaps are scored like internal gaps.
"""
import random

import pytest

from helpers import EDGE_CASES, RANDOM_CASES, TOL, brute_force_components, random_alignment
from src.w_sop.sop.ranwez import OrigSPScore


def check_orig_components(orig: OrigSPScore, alignment: list[str], go_cost: float, ge_cost: float):
    subs, gap_e, gap_o = brute_force_components(orig, alignment)
    assert orig.compute_orig_sp_s_and_sp_ge(alignment) == pytest.approx(subs + gap_e * ge_cost, abs=TOL)
    assert orig.compute_orig_sp_gap_open(alignment) == pytest.approx(gap_o * go_cost, abs=TOL)
    assert orig.compute_orig_efficient_sp(alignment) == pytest.approx(
        subs + gap_e * ge_cost + gap_o * go_cost, abs=TOL)


@pytest.mark.parametrize('alignment', EDGE_CASES)
def test_orig_matches_brute_force_edge_cases(model, alignment):
    orig, _, go_cost, ge_cost, _ = model
    check_orig_components(orig, alignment, go_cost, ge_cost)


def test_orig_empty_alignment(model):
    orig, _, _, _, _ = model
    assert orig.compute_orig_efficient_sp([]) == 0


def test_orig_matches_brute_force_random(model):
    orig, _, go_cost, ge_cost, _ = model
    rnd = random.Random(7)
    for _ in range(RANDOM_CASES):
        check_orig_components(orig, random_alignment(rnd), go_cost, ge_cost)
