"""
Validation of the efficient intergroup wSoP (IntergroupSPScore.compute_efficient_intergroup_w_sp), the score used by
iterative refinement to compare two groups of an alignment.

- against a brute-force computation over the pairs made of one sequence of each group
- against SPScore: SP(group1 + group2) = SP(group1) + SP(group2) + intergroup SP
- against MAFFT's pair-by-pair intergroup_score (mltaln9.c), ported below, which has no gap extension cost
"""
import random

import pytest

from helpers import ALPHABET, TOL
from src.w_sop.evo_model import EvoModel
from src.w_sop.sop.efficient import SPScore
from src.w_sop.sop.intergroup import IntergroupSPScore

INTERGROUP_MODELS = [('BLOSUM50', -10, -0.5), ('BLOSUM62', -11, -1), ('BLOSUM62', -11, 0)]
RANDOM_CASES = 1000


def brute_force_intergroup_components(sp, group1: list[str], group2: list[str], w1: list[float], w2: list[float]
                                      ) -> tuple[float, float, float]:
    """Returns the weighted (substitution score, gap positions, gap openings) summed over the intergroup pairs."""
    subs = gap_e = gap_o = 0
    for i in range(len(group1)):
        for j in range(len(group2)):
            kept = [(a, b) for a, b in zip(group1[i], group2[j]) if not (a == '-' and b == '-')]
            seq_i = [a for a, _ in kept]
            seq_j = [b for _, b in kept]
            pair_w = w1[i] * w2[j]
            for a, b in kept:
                if a != '-' and b != '-':
                    subs += sp.subst(a, b) * pair_w
            for seq in (seq_i, seq_j):
                gap_e += seq.count('-') * pair_w
                gap_o += sum(1 for k, c in enumerate(seq) if c == '-' and (k == 0 or seq[k - 1] != '-')) * pair_w
    return subs, gap_e, gap_o


def mafft_intergroup_score(sp, seq1: list[str], seq2: list[str], eff1: list[float], eff2: list[float]) -> float:
    """
    mltaln9.c: intergroup_score() - value = sum_i sum_j eff1[i] * eff2[j] * S(seq1[i], seq2[j]).
    S skips the columns where both have a gap, adds the matrix score of every other column (0 against a gap)
    and the gap opening cost once per gap run.
    """
    def score(a: str, b: str) -> float:
        return 0 if a in ('-', '\0') or b in ('-', '\0') else sp.subst(a, b)

    def character_at(sequence: str, position: int) -> str:  # reading past the end of a C string gives '\0'
        return sequence[position] if position < len(sequence) else '\0'

    length = len(seq1[0])
    len2 = length - 2
    value = 0.0
    for i in range(len(seq1)):
        for j in range(len(seq2)):
            mseq1, mseq2 = seq1[i], seq2[j]
            tmpscore = 0.0
            k = 0
            while k < length:
                ms1 = character_at(mseq1, k)
                ms2 = character_at(mseq2, k)
                if ms1 == '-' and ms2 == '-':
                    k += 1
                    continue
                tmpscore += score(ms1, ms2)
                if ms1 == '-' or ms2 == '-':
                    gapped_seq = mseq1 if ms1 == '-' else mseq2
                    tmpscore += sp.go_cost
                    k += 1
                    while character_at(gapped_seq, k) == '-':  # skip the rest of the gap run
                        k += 1
                    k -= 1
                    if k > len2:
                        break
                k += 1
            value += tmpscore * eff1[i] * eff2[j]
    return value


def random_group(rnd: random.Random, n: int, seq_len: int, gap_prob: float) -> list[str]:
    rows = []
    for _ in range(n):
        row = []
        in_gap = False
        for _ in range(seq_len):
            in_gap = rnd.random() < (0.7 if in_gap else gap_prob)
            row.append('-' if in_gap else rnd.choice(ALPHABET))
        rows.append(''.join(row))
    return rows


def random_groups(rnd: random.Random) -> tuple[list[str], list[str], list[float], list[float]]:
    seq_len = rnd.randint(1, 20)
    gap_prob = rnd.choice([0, 0.2, 0.5, 0.9])
    group1 = random_group(rnd, rnd.randint(1, 5), seq_len, gap_prob)
    group2 = random_group(rnd, rnd.randint(1, 5), seq_len, gap_prob)
    return group1, group2, [rnd.random() * 2 for _ in group1], [rnd.random() * 2 for _ in group2]


# groups covering the cases the gap-opening sweep must handle
EDGE_CASES = [
    (['AC--GT'], ['A--TG-']),  # overlapping gaps and a terminal gap
    (['A----C'], ['AG--KC']),  # gap of group 2 covered by the gap of group 1
    (['--AC--'], ['----AC']),  # leading gaps
    (['------'], ['ACDEFG']),  # a sequence with no residue
    (['A--D', 'A-ND'], ['AR-D']),  # gap intervals ending in the same column
    (['ARND', 'ARNE'], ['CRND', 'C--D']),  # no gap in group 1
    (['BZX*', 'ARND'], ['ZZ-X']),  # ambiguity codes
]


@pytest.fixture(params=INTERGROUP_MODELS, ids=[f'{m[0]}_ge{m[2]}' for m in INTERGROUP_MODELS])
def intergroup_model(request):
    matrix_file_name, go_cost, ge_cost = request.param
    evo_model = EvoModel(go_cost, ge_cost, matrix_file_name)
    return IntergroupSPScore(evo_model), SPScore(evo_model), go_cost, ge_cost


def check_intergroup_components(inter: IntergroupSPScore, group1: list[str], group2: list[str],
                                w1: list[float], w2: list[float], go_cost: float, ge_cost: float):
    subs, gap_e, gap_o = brute_force_intergroup_components(inter, group1, group2, w1, w2)
    assert sum(inter.compute_intergroup_w_sp_s_and_sp_ge(group1, group2, w1, w2)) == pytest.approx(
        subs + gap_e * ge_cost, abs=TOL)
    assert inter.compute_intergroup_w_sp_gap_open(group1, group2, w1, w2) == pytest.approx(gap_o * go_cost, abs=TOL)
    assert inter.compute_efficient_intergroup_w_sp(group1, group2, w1, w2) == pytest.approx(
        subs + gap_e * ge_cost + gap_o * go_cost, abs=TOL)


@pytest.mark.parametrize('group1, group2', EDGE_CASES)
def test_intergroup_matches_brute_force_edge_cases(intergroup_model, group1, group2):
    inter, _, go_cost, ge_cost = intergroup_model
    w1 = [0.5 + 0.25 * i for i in range(len(group1))]
    w2 = [1.5 - 0.25 * j for j in range(len(group2))]
    check_intergroup_components(inter, group1, group2, w1, w2, go_cost, ge_cost)


def test_intergroup_matches_brute_force_random(intergroup_model):
    inter, _, go_cost, ge_cost = intergroup_model
    rnd = random.Random(7)
    for _ in range(RANDOM_CASES):
        group1, group2, w1, w2 = random_groups(rnd)
        check_intergroup_components(inter, group1, group2, w1, w2, go_cost, ge_cost)


def test_intergroup_is_whole_sp_minus_inner_groups(intergroup_model):
    inter, sp, _, _ = intergroup_model
    rnd = random.Random(11)
    for _ in range(RANDOM_CASES):
        group1, group2, w1, w2 = random_groups(rnd)
        whole = sp.compute_efficient_w_sp(group1 + group2, w1 + w2)
        inner = sp.compute_efficient_w_sp(group1, w1) + sp.compute_efficient_w_sp(group2, w2)
        assert inter.compute_efficient_intergroup_w_sp(group1, group2, w1, w2) == pytest.approx(
            whole - inner, rel=1e-9, abs=1e-6)


def test_intergroup_without_gap_extension_matches_mafft_intergroup_score():
    inter = IntergroupSPScore(EvoModel(-11, 0, 'BLOSUM62'))
    rnd = random.Random(13)
    for _ in range(RANDOM_CASES):
        group1, group2, w1, w2 = random_groups(rnd)
        assert inter.compute_efficient_intergroup_w_sp(group1, group2, w1, w2) == pytest.approx(
            mafft_intergroup_score(inter, group1, group2, w1, w2), rel=1e-9, abs=1e-6)


def test_intergroup_is_symmetric(intergroup_model):
    inter, _, _, _ = intergroup_model
    rnd = random.Random(17)
    for _ in range(RANDOM_CASES // 10):
        group1, group2, w1, w2 = random_groups(rnd)
        assert inter.compute_efficient_intergroup_w_sp(group1, group2, w1, w2) == pytest.approx(
            inter.compute_efficient_intergroup_w_sp(group2, group1, w2, w1), rel=1e-9, abs=TOL)


def test_intergroup_empty_group(intergroup_model):
    inter, _, _, _ = intergroup_model
    assert inter.compute_efficient_intergroup_w_sp([], ['ARND'], [], [1]) == 0


@pytest.mark.parametrize('group1, group2', [
    (['ARND'], ['AR']),  # group 2 shorter
    (['AR'], ['ARND']),  # group 2 longer
    (['ARND', 'AR'], ['ARND']),  # unequal lengths inside one group
])
def test_intergroup_rejects_unaligned_groups(intergroup_model, group1, group2):
    inter, _, _, _ = intergroup_model
    with pytest.raises(ValueError):
        inter.compute_efficient_intergroup_w_sp(group1, group2, [1] * len(group1), [1] * len(group2))
