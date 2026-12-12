from src.w_sop.evo_model import EvoModel
from src.w_sop.gap_interval import GapInterval, compute_gap_intervals
from src.w_sop.matrix import load_matrix, translate_to_matrix_index

"""
    Efficient weighted SP score (wSoP) between two groups of an alignment, as used in iterative refinement:
    the alignment is split into two groups, the groups are realigned and the score between them is compared
    before and after. Only the pairs made of one sequence of each group are scored (pair i, j weighted by w_i * w_j),
    with the same scoring as SPScore. With ge_cost == 0 this is MAFFT's intergroup_score (mltaln9.c).
"""


class IntergroupSPScore:
    """Efficient weighted SP score (wSoP) between two groups, linear in the number of sequences per column."""

    w_matrix: list[list[int]]
    code_to_index_dict: dict[str, int]
    go_cost: int
    ge_cost: float
    model_name: str

    def __init__(self, evo_model: EvoModel):
        w_matrix, code_to_index_dict = load_matrix(evo_model.matrix_file_name)
        self.w_matrix = w_matrix
        self.code_to_index_dict = code_to_index_dict
        self.go_cost = evo_model.go_cost
        self.ge_cost = evo_model.ge_cost
        self.model_name = evo_model.name

    def compute_w_histo(self, group: list[str], w: list[float], col: int) -> dict[int, float]:
        """Total weight of the sequences of the group per letter in the column, gap at index -1."""
        histo: dict[int, float] = {}
        for i in range(len(group)):
            char = group[i][col]
            char_index = -1 if char == '-' else translate_to_matrix_index(char, self.code_to_index_dict)
            histo[char_index] = histo.get(char_index, 0) + w[i]
        return histo

    def get_pair_score(self, i: int, j: int) -> float:
        """Score of two matrix indices, -1 is a gap: letter/letter from the matrix, letter/gap ge_cost, gap/gap 0."""
        if i == -1 and j == -1:
            return 0
        if i == -1 or j == -1:
            return self.ge_cost
        return self.w_matrix[i][j]

    def subst(self, a: str, b: str) -> int:
        return self.w_matrix[
            translate_to_matrix_index(a, self.code_to_index_dict)][
            translate_to_matrix_index(b, self.code_to_index_dict)]

    '''
        Substitution and gap extension part, column by column with weighted letter histograms:
            column score = sum_a sum_b score(a, b) * sum1[a] * sum2[b]
        sum1[a] is the total weight of the group-1 sequences with letter a in the column. Every pair joins one
        sequence of each group, so no pair is a sequence with itself and the (sum^2 - sq_sum) / 2 term of
        SPScore.compute_w_sp_s_and_sp_ge is not needed.
        Cost: O(L * (n1 + n2 + k1 * k2)), k = number of different letters in a column, instead of O(L * n1 * n2).
    '''

    def compute_intergroup_w_sp_s_and_sp_ge(self, group1: list[str], group2: list[str],
                                            w1: list[float], w2: list[float]) -> list[float]:
        if len(group1) == 0 or len(group2) == 0:
            return []
        seq_len: int = len(group1[0])
        sp_subs_and_ge_score: list[float] = []
        for col in range(seq_len):
            sp_subs_and_ge_score.append(0)
            histo1 = self.compute_w_histo(group1, w1, col)
            histo2 = self.compute_w_histo(group2, w2, col)
            for char_i, sum_i in histo1.items():
                for char_j, sum_j in histo2.items():
                    sp_subs_and_ge_score[col] += self.get_pair_score(char_i, char_j) * sum_i * sum_j
        return sp_subs_and_ge_score

    '''
        Gap opening part (SPScore.compute_w_sp_gap_open, adapted to two groups).
        In one pair (after removing the columns where both have a gap) a gap interval g of one sequence costs one
        gap opening unless the other sequence has a single gap interval that covers g completely. So for an
        interval g of group 1:
            cost(g) = go_cost * w(g) * (W2 - weight of the group-2 intervals covering g)
        and symmetrically for the intervals of group 2. When the sweep reaches the end column of g, the intervals
        of the other group that contain g.start and are still open (end >= g.end) are exactly those that cover g.
        Intervals ending in the current column are removed only after both groups are processed, so an interval
        ending in the same column still counts as covering.
        Cost: O(n1 * L + n2 * L) (plus the total gap length).
    '''

    def compute_intergroup_w_sp_gap_open(self, group1: list[str], group2: list[str],
                                         w1: list[float], w2: list[float]) -> float:
        if len(group1) == 0 or len(group2) == 0:
            return 0
        seq_len: int = len(group1[0])
        sum_w1 = sum(w1)
        sum_w2 = sum(w2)
        nb_open_gap1, gap_closing1 = self.compute_open_gaps(group1, w1, seq_len)
        nb_open_gap2, gap_closing2 = self.compute_open_gaps(group2, w2, seq_len)
        sp_gp_open = 0  # part of the SP score related to gap opening costs
        for col in range(seq_len):
            for gap_interval in gap_closing1[col]:
                gpo_w = sum_w2 - nb_open_gap2[gap_interval.start]
                sp_gp_open += gpo_w * gap_interval.w * self.go_cost
            for gap_interval in gap_closing2[col]:
                gpo_w = sum_w1 - nb_open_gap1[gap_interval.start]
                sp_gp_open += gpo_w * gap_interval.w * self.go_cost
            for nb_open_gap, gap_closing in ((nb_open_gap1, gap_closing1), (nb_open_gap2, gap_closing2)):
                for gap_interval in gap_closing[col]:
                    for k in range(gap_interval.start, gap_interval.end + 1):
                        nb_open_gap[k] -= gap_interval.w
        return sp_gp_open

    @staticmethod
    def compute_open_gaps(group: list[str], w: list[float], seq_len: int) -> tuple[list[float], list[list[GapInterval]]]:
        """Weight of the gap intervals containing every column, and the gap intervals by their end column."""
        nb_open_gap: list[float] = [0] * seq_len
        gap_closing: list[list[GapInterval]] = [[] for _ in range(seq_len)]
        for index, seq_i in enumerate(group):
            for gap_interval in compute_gap_intervals(list(seq_i), w[index]):
                for k in range(gap_interval.start, gap_interval.end + 1):
                    nb_open_gap[k] += gap_interval.w
                gap_closing[gap_interval.end].append(gap_interval)
        return nb_open_gap, gap_closing

    @staticmethod
    def check_aligned(group1: list[str], group2: list[str]) -> None:
        """The two groups must be parts of one alignment: every sequence has the same length."""
        if len({len(seq) for seq in group1 + group2}) > 1:
            raise ValueError('All the sequences of the two groups must have the same length')

    def compute_efficient_intergroup_w_sp(self, group1: list[str], group2: list[str],
                                          w1: list[float], w2: list[float]) -> float:
        self.check_aligned(group1, group2)
        sp_s_and_ge_score: list[float] = self.compute_intergroup_w_sp_s_and_sp_ge(group1, group2, w1, w2)
        sp_gp_open = self.compute_intergroup_w_sp_gap_open(group1, group2, w1, w2)
        return sum(sp_s_and_ge_score) + sp_gp_open
