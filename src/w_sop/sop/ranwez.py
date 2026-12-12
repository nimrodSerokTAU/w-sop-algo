from src.w_sop.evo_model import EvoModel
from src.w_sop.matrix import load_matrix, translate_to_matrix_index

"""
    implementation of Ranwez's functions:
    (Ranwez V. 2016. Two Simple and Efficient Algorithms to Compute the SP-Score Objective Function of a 
        Multiple Sequence Alignment. PLoS One 11:e0160043)
"""


class OrigGapInterval:
    start: int
    end: int
    gs_cost: int
    ge_cost: int

    def __init__(self, gs_cost: int, ge_cost: int):
        self.gs_cost = gs_cost
        self.ge_cost = ge_cost

    def set_start(self, start: int):
        self.start = start

    def set_end(self, end: int):
        self.end = end

    def get_len(self) -> int:
        return self.end - self.start + 1

    def g_cost(self) -> int:
        return self.get_len() * self.ge_cost + self.gs_cost

    def is_empty(self) -> bool:
        return not hasattr(self, 'start')

    def copy_me(self) -> 'OrigGapInterval':
        new_one = OrigGapInterval(self.gs_cost, self.ge_cost)
        new_one.set_start(self.start)
        new_one.set_end(self.end)
        return new_one

    def is_equal_to(self, other_interval: 'OrigGapInterval') -> bool:
        return self.start == other_interval.start and self.end == other_interval.end

    def is_included_in(self, other_interval: 'OrigGapInterval') -> bool:
        return self.start >= other_interval.start and self.end <= other_interval.end

    def intersection_with(self, other_interval: 'OrigGapInterval') -> int:
        return min(self.end, other_interval.end) - max(self.start, other_interval.start)


class OrigSPScore:
    w_matrix: list[list[int]]
    code_to_index_dict: dict[str, int]
    gs_cost: int
    ge_cost: float

    def __init__(self, evo_model: EvoModel):
        w_matrix, code_to_index_dict = load_matrix(evo_model.matrix_file_name)
        self.w_matrix = w_matrix
        self.code_to_index_dict = code_to_index_dict
        self.gs_cost = evo_model.go_cost
        self.ge_cost = evo_model.ge_cost

    def compute_orig_sp_s_and_sp_ge(self, profile: list[str]) -> float:
        if len(profile) == 0:
            return 0
        options_count = len(self.w_matrix[0])
        seq_len: int = len(profile[0])
        n = len(profile)
        sp_score_subs: int = 0
        sp_score_gap_e: int = 0
        for k in range(seq_len):
            histo = [0] * options_count
            nb_gaps = 0
            for i in range(n):
                char = profile[i][k]
                if char == '-':
                    nb_gaps += 1
                else:
                    char_index = translate_to_matrix_index(char, self.code_to_index_dict)
                    histo[char_index] += 1
            sp_score_gap_e += nb_gaps * (n - nb_gaps)  # each (gap, residue) pair pays one gap extension
            for i in range(options_count):
                if histo[i] != 0:
                    sp_score_subs += int(self.w_matrix[i][i] * histo[i] * (histo[i] - 1) / 2)
                    for j in range(i + 1, options_count):
                        if histo[j] != 0:
                            sp_score_subs += self.w_matrix[i][j] * histo[i] * histo[j]
        return sp_score_subs + sp_score_gap_e * self.ge_cost

    def compute_orig_gap_intervals(self, seq_i: list[str]) -> list[OrigGapInterval]:
        seq_len: int = len(seq_i)
        gap_intervals_list: list[OrigGapInterval] = []
        gap_interval = OrigGapInterval(gs_cost=self.gs_cost, ge_cost=self.ge_cost)
        for k in range(seq_len):
            if seq_i[k] == '-' and gap_interval.is_empty():  # start a new gap interval
                gap_interval.set_start(start=k)
            if seq_i[k] != '-' and not gap_interval.is_empty():  # the current gap interval finish at previous position
                gap_interval.end = k - 1
                gap_intervals_list.append(
                    gap_interval.copy_me())  # append a copy of gp_interval to the list gap_intervals_list
                gap_interval = OrigGapInterval(gs_cost=self.gs_cost, ge_cost=self.ge_cost)
        if not gap_interval.is_empty():  # handle terminal gap if any
            gap_interval.end = seq_len - 1
            gap_intervals_list.append(
                gap_interval.copy_me())  # append a copy of gp_interval to the list gap_intervals_list
        return gap_intervals_list

    def subst(self, a: str, b: str) -> int:
        return self.w_matrix[
            translate_to_matrix_index(a, self.code_to_index_dict)][
            translate_to_matrix_index(b, self.code_to_index_dict)]

    def compute_orig_sp_gap_open(self, profile: list[str]) -> int:
        if len(profile) == 0:
            return 0
        seq_len: int = len(profile[0])
        n = len(profile)
        nb_open_gap = [0] * seq_len
        gap_closing = [[] for i in range(seq_len)]
        for seq_i in profile:
            # construct gap_intervals_list in O(L) and update nb_open_gap and gap_closing arrays
            gap_intervals_list = self.compute_orig_gap_intervals(list(seq_i))
            for gap_interval in gap_intervals_list:
                for k in range(gap_interval.start, gap_interval.end + 1):
                    nb_open_gap[k] += 1
                gap_closing[gap_interval.end].append(gap_interval)
        sp_gp_open = 0  # part of the SP score related to gap opening costs
        for i in range(seq_len):
            for gap_interval in gap_closing[i]:
                # sequences gapped at start that are still open cover this whole interval (no opening against them)
                sp_gp_open += (n - nb_open_gap[gap_interval.start]) * self.gs_cost
            for gap_interval in gap_closing[i]:
                for k in range(gap_interval.start, gap_interval.end + 1):
                    nb_open_gap[k] -= 1
        return sp_gp_open

    def compute_orig_efficient_sp(self, alignment: list[str]) -> float:
        sp_s_and_ge_score: float = self.compute_orig_sp_s_and_sp_ge(alignment)
        sp_gp_open = self.compute_orig_sp_gap_open(alignment)
        return sp_s_and_ge_score + sp_gp_open
