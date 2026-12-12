from src.w_sop.evo_model import EvoModel
from src.w_sop.gap_interval import compute_gap_intervals
from src.w_sop.matrix import load_matrix, translate_to_matrix_index


class NaiveSPScore:
    """Naive weighted SP score (wSoP): every pair of sequences is scored explicitly, O(n^2 L)."""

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

    def compute_naive_sp_score(self, alignment: list[str], seq_w_options: list[list[float]] = None) -> list[int]:
        if seq_w_options is None:
            seq_w_options = [[1] * len(alignment)]
        weight_options_count: int = len(seq_w_options)
        if len(alignment) == 0:
            return [0] * weight_options_count
        seq_len: int = len(alignment[0])
        sp_score_subs: list[int] = [0] * weight_options_count
        sp_score_gaps: list[int] = [0] * weight_options_count
        for i in range(len(alignment)):
            seq_i = alignment[i]
            for j in range(i + 1, len(alignment)):
                seq_j = alignment[j]
                clean_seq_i: list[str] = []
                clean_seq_j: list[str] = []
                seq_weights_multiplication = [seq_w_options[w_option_index][i] * seq_w_options[w_option_index][j] for
                                              w_option_index in range(weight_options_count)]
                for k in range(seq_len):
                    if not (seq_i[k] == '-' and seq_j[k] == '-'):
                        clean_seq_i.append(seq_i[k])
                        clean_seq_j.append(seq_j[k])
                    if seq_i[k] != '-' and seq_j[k] != '-':
                        for w_option_index in range(weight_options_count):
                            sp_score_subs[w_option_index] += self.subst(seq_i[k], seq_j[k]) * \
                                                             seq_weights_multiplication[w_option_index]
                for gap_interval in (
                        compute_gap_intervals(clean_seq_i, 0) + compute_gap_intervals(clean_seq_j, 0)):
                    for w_option_index in range(weight_options_count):
                        sp_score_gaps[w_option_index] += gap_interval.g_cost(self.go_cost, self.ge_cost) * \
                                                         seq_weights_multiplication[w_option_index]
        return [sp_score_subs[w_op] + sp_score_gaps[w_op] for w_op in range(weight_options_count)]

    def compute_naive_sp_score_per_col(self, profile: list[str], w: list[float]) -> tuple[
        list[float], list[float], list[float]]:
        seq_len: int = len(profile[0])
        sp_score_subs: list[float] = [0] * seq_len
        sp_score_gap_o: list[float] = [0] * seq_len
        sp_score_gap_e: list[float] = [0] * seq_len
        for i in range(len(profile)):
            seq_i = profile[i]
            for j in range(i + 1, len(profile)):
                seq_j = profile[j]
                clean_seq_i: list[str] = []
                clean_seq_j: list[str] = []
                seq_weights_multiplication = w[i] * w[j]
                for k in range(seq_len):
                    if not (seq_i[k] == '-' and seq_j[k] == '-'):
                        clean_seq_i.append(seq_i[k])
                        clean_seq_j.append(seq_j[k])
                    if seq_i[k] != '-' and seq_j[k] != '-':
                        sp_score_subs[k] += self.subst(seq_i[k], seq_j[k]) * seq_weights_multiplication
                    elif seq_i[k] == '-' and seq_j[k] != '-':
                        sp_score_gap_e[k] += self.ge_cost * seq_weights_multiplication
                        # a gap opens unless the previous column kept for this pair is a gap too
                        if len(clean_seq_i) == 1 or clean_seq_i[-2] != '-':
                            sp_score_gap_o[k] += self.go_cost * seq_weights_multiplication
                    elif seq_j[k] == '-' and seq_i[k] != '-':
                        sp_score_gap_e[k] += self.ge_cost * seq_weights_multiplication
                        if len(clean_seq_j) == 1 or clean_seq_j[-2] != '-':
                            sp_score_gap_o[k] += self.go_cost * seq_weights_multiplication
        return sp_score_subs, sp_score_gap_o, sp_score_gap_e

    def subst(self, a: str, b: str) -> int:
        return self.w_matrix[
            translate_to_matrix_index(a, self.code_to_index_dict)][
            translate_to_matrix_index(b, self.code_to_index_dict)]
