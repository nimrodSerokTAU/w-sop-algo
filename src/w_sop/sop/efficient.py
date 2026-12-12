from src.w_sop.evo_model import EvoModel
from src.w_sop.gap_interval import compute_gap_intervals
from src.w_sop.matrix import load_matrix, translate_to_matrix_index


class SPScore:
    """Efficient weighted SP score (wSoP), linear in the number of sequences per column."""

    w_matrix: list[list[int]]
    code_to_index_dict: dict[str, int]
    go_cost: int
    ge_cost: float
    go_cost_extremities: int
    model_name: str

    def __init__(self, evo_model: EvoModel):
        w_matrix, code_to_index_dict = load_matrix(evo_model.matrix_file_name)
        self.w_matrix = w_matrix
        self.code_to_index_dict = code_to_index_dict
        self.go_cost = evo_model.go_cost
        self.ge_cost = evo_model.ge_cost
        self.model_name = evo_model.name

    '''This is the improved function'''

    def compute_w_sp_s_and_sp_ge(self, alignment: list[str], seq_w: list[float]) -> list[float]:
        if len(alignment) == 0:
            return []
        options_count = len(self.w_matrix[0]) + 1
        seq_len: int = len(alignment[0])
        sp_subs_and_ge_score: list[float] = []
        for col in range(seq_len):
            sp_subs_and_ge_score.append(0)
            histo: list[dict] = []
            for opt in range(options_count):
                histo.append({'count': 0, 'sq_sum': 0, 'sum': 0})
            for i in range(len(alignment)):
                char = alignment[i][col]
                char_index = -1 if char == '-' else translate_to_matrix_index(char, self.code_to_index_dict)
                histo[char_index]['count'] += 1
                histo[char_index]['sum'] += seq_w[i]
                histo[char_index]['sq_sum'] += (seq_w[i] * seq_w[i])
            for char_i in range(options_count - 1):  # limited number
                if histo[char_i]['count'] != 0:
                    sp_subs_and_ge_score[col] += float(self.get_pair_score(char_i, char_i) *
                                                       (histo[char_i]['sum'] * histo[char_i]['sum'] - histo[char_i]['sq_sum']) / 2)
                    for j in range(char_i + 1, options_count):
                        if histo[j]['count'] != 0:
                            sp_subs_and_ge_score[col] += (self.get_pair_score(char_i, j) *
                                                          histo[char_i]['sum'] * histo[j]['sum'])
        return sp_subs_and_ge_score

    def get_pair_score(self, i: int, j: int):
        min_i = min(i, j)
        max_j = max(i, j)
        if j < len(self.w_matrix):
            return self.w_matrix[min_i][max_j]
        return self.ge_cost

    def subst(self, a: str, b: str) -> int:
        return self.w_matrix[
            translate_to_matrix_index(a, self.code_to_index_dict)][
            translate_to_matrix_index(b, self.code_to_index_dict)]

    '''This is the improved function'''

    def compute_w_sp_gap_open(self, alignment: list[str], w: list[float]) -> float:
        if len(alignment) == 0:
            return 0
        seq_len: int = len(alignment[0])
        n = len(alignment)
        nb_open_gap = []
        for col in range(seq_len):
            nb_open_gap.append({'count': 0, 'sum': 0})
        gap_closing = [[] for i in range(seq_len)]
        sum_w = sum(w)
        for index, seq_i in enumerate(alignment):
            # construct gap_intervals_list in O(L) and update nb_open_gap and gap_closing arrays
            gap_intervals_list = compute_gap_intervals(list(seq_i), w[index])
            for gap_interval in gap_intervals_list:
                for k in range(gap_interval.start, gap_interval.end + 1):
                    nb_open_gap[k]['count'] += 1
                    nb_open_gap[k]['sum'] += gap_interval.w
                gap_closing[gap_interval.end].append(gap_interval)
        sp_gp_open = 0  # part of the SP score related to gap opening costs
        for col in range(seq_len):
            for gap_interval in gap_closing[col]:
                gpo_w = sum_w - nb_open_gap[gap_interval.start]['sum']
                sp_gp_open += gpo_w * gap_interval.w * self.go_cost
            for gap_interval in gap_closing[col]:
                for k in range(gap_interval.start, gap_interval.end + 1):
                    nb_open_gap[k]['count'] -= 1
                    nb_open_gap[k]['sum'] -= gap_interval.w
        return sp_gp_open

    def compute_efficient_w_sp(self, alignment: list[str], w: list[float]) -> float:
        sp_s_and_ge_score: list[float] = self.compute_w_sp_s_and_sp_ge(alignment, w)
        sp_gp_open = self.compute_w_sp_gap_open(alignment, w)
        return sum(sp_s_and_ge_score) + sp_gp_open
