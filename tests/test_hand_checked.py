
"""Small hand-checked alignments with known naive wSoP scores, compared with the efficient wSoP."""
from src.w_sop.evo_model import EvoModel
from src.w_sop.msa import MSA
from src.w_sop.sop.efficient import SPScore
from src.w_sop.sop.naive import NaiveSPScore


def test_compute_sp_s_and_sp_ge_w_a():  # our function
    sp: SPScore = SPScore(EvoModel(0, -5, 'BLOSUM50'))
    naive: NaiveSPScore = NaiveSPScore(EvoModel(0, -5, 'BLOSUM50'))
    profile: list[str] = [
        'ARNDCAHI',
        'AACQAAAI',
        'AACQEAHI',
        'ARCIEGHI',
        'AACIEGHI',
        'AACQEGHI'
    ]
    w = [2, 3, 5, 7, 8, 14]

    naive_score = naive.compute_naive_sp_score(profile, [w])
    n_v_c_sp_score_subs, n_v_c_sp_score_gap_o, n_v_c_sp_score_gap_e = naive.compute_naive_sp_score_per_col(profile, w)
    assert naive_score == [22534]
    assert naive_score[0] == sum(n_v_c_sp_score_subs) + sum(n_v_c_sp_score_gap_o) + sum(n_v_c_sp_score_gap_e)
    sp_subs_and_ge_score = sp.compute_w_sp_s_and_sp_ge(profile, w)
    assert naive_score[0] == sum(sp_subs_and_ge_score)
    assert n_v_c_sp_score_subs == sp_subs_and_ge_score


def test_compute_sp_s_and_sp_ge_w_b():  # our function
    sp: SPScore = SPScore(EvoModel(0, -5, 'BLOSUM50'))
    naive: NaiveSPScore = NaiveSPScore(EvoModel(0, -5, 'BLOSUM50'))
    profile: list[str] = [
        'ARNDC---HI',
        'AA-DCQ--AI',
        'AA--CQEAHI',
        'AR--CIEGHI',
        'AA--CIEGHI',
        'AA--CQEGHI'
    ]
    w = [2, 3, 5, 7, 8, 14]
    naive_score = naive.compute_naive_sp_score(profile, [w])
    n_v_c_sp_score_subs, n_v_c_sp_score_gap_o, n_v_c_sp_score_gap_e = naive.compute_naive_sp_score_per_col(profile, w)
    assert naive_score == [20679]
    assert naive_score[0] == sum(n_v_c_sp_score_subs) + sum(n_v_c_sp_score_gap_o) + sum(n_v_c_sp_score_gap_e)
    sp_subs_and_ge_score = sp.compute_w_sp_s_and_sp_ge(profile, w)
    assert naive_score[0] == sum(sp_subs_and_ge_score)


def test_compute_sp_s_and_sp_ge_c():  # our function
    sp: SPScore = SPScore(EvoModel(-20, -5, 'BLOSUM50'))
    naive: NaiveSPScore = NaiveSPScore(EvoModel(-20, -5, 'BLOSUM50'))
    profile: list[str] = [
        'ARNDCHI',
        'ANNDCAI',
        'AA--CHI',
        'AR--CHI',

    ]
    naive_score = naive.compute_naive_sp_score(profile, [[1, 1, 1, 1]])
    assert naive_score == [57]
    compute_efficient_sp_score = sp.compute_efficient_w_sp(profile, [1, 1, 1, 1])
    assert naive_score[0] == compute_efficient_sp_score


def test_compute_sp_s_and_sp_ge_w_c():  # our function
    sp: SPScore = SPScore(EvoModel(-12, -5, 'BLOSUM50'))
    naive: NaiveSPScore = NaiveSPScore(EvoModel(-12, -5, 'BLOSUM50'))
    profile: list[str] = [
        'LLKYR-K',
        'Y--ERAK',
        'YL----K',
        'YLKE-AK'
    ]
    w = [5, 7, 8, 14]
    naive_score = naive.compute_naive_sp_score(profile, [w])
    assert naive_score == [-7043]
    sp_subs_and_ge_score = sp.compute_w_sp_s_and_sp_ge(profile, w)
    sp_gp_open = sp.compute_w_sp_gap_open(profile, w)
    assert naive_score[0] == sum(sp_subs_and_ge_score) + sp_gp_open


def test_compute_sp_s_and_sp_ge_w_d():  # our function
    sp: SPScore = SPScore(EvoModel(-12, -5, 'BLOSUM50'))
    naive: NaiveSPScore = NaiveSPScore(EvoModel(-12, -5, 'BLOSUM50'))
    profile: list[str] = [
        'ARNDC---HI',
        'AA-DCQ--AI',
        'AA--CQEAHI',
        'AR--CIEGHI',
        'AA--CIEGHI',
        'AA--CQEGHI'
    ]
    w = [2, 3, 5, 7, 8, 14]
    naive_score = naive.compute_naive_sp_score(profile, [w])
    assert naive_score == [16455]
    sp_subs_and_ge_score = sp.compute_w_sp_s_and_sp_ge(profile, w)
    sp_gp_open = sp.compute_w_sp_gap_open(profile, w)
    assert naive_score[0] == sum(sp_subs_and_ge_score) + sp_gp_open


def test_compute_sp_regular_to_sp_balanced():  # our function
    sp: SPScore = SPScore(EvoModel(-12, -5, 'BLOSUM50'))
    naive: NaiveSPScore = NaiveSPScore(EvoModel(-12, -5, 'BLOSUM50'))
    profile: list[str] = [
        'ARNDC---HI',
        'AA-DCQ--AI',
        'AA--CQEAHI',
        'AR--CIEGHI',
        'AA--CIEGHI',
        'AA--CQEGHI'
    ]
    w = [1] * 6
    naive_score = naive.compute_naive_sp_score(profile, [w])
    assert naive_score == [146]
    w = [1 / 6] * 6
    naive_score = naive.compute_naive_sp_score(profile, [w])
    assert abs(naive_score[0] * 6 * 6 - 146) < 0.00001

    sp_subs_and_ge_score = sp.compute_w_sp_s_and_sp_ge(profile, w)
    sp_gp_open = sp.compute_w_sp_gap_open(profile, w)
    assert abs(naive_score[0] - (sum(sp_subs_and_ge_score) + sp_gp_open)) < 0.00001


def create_msa_from_seqs_and_names(data_name: str, seqs: list[str], names: list[str]) -> MSA:
    msa = MSA(data_name)
    for i in range(len(seqs)):
        msa.add_sequence_to_me(seqs[i], names[i])
    return msa
