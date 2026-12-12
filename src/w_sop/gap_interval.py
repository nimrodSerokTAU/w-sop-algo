class GapInterval:
    start: int
    end: int
    w: float

    def __init__(self, w: float):
        self.w = w

    def set_start(self, start: int):
        self.start = start

    def set_end(self, end: int):
        self.end = end

    def get_len(self) -> int:
        return self.end - self.start + 1

    def g_cost(self, gs_cost: float, ge_cost: float) -> float:
        return self.get_len() * ge_cost + gs_cost

    def is_empty(self) -> bool:
        return not hasattr(self, 'start')

    def copy_me(self) -> 'GapInterval':
        new_one = GapInterval(self.w)
        new_one.set_start(self.start)
        new_one.set_end(self.end)
        return new_one


def compute_gap_intervals(seq_i: list[str], seq_w: float) -> list[GapInterval]:
    seq_len: int = len(seq_i)
    gap_intervals_list: list[GapInterval] = []
    gap_interval = GapInterval(seq_w)
    for k in range(seq_len):
        if seq_i[k] == '-' and gap_interval.is_empty():  # start rooted_longest_path_mid new gap interval
            gap_interval.set_start(start=k)
        if seq_i[k] != '-' and not gap_interval.is_empty():  # the current gap interval finish at previous position
            gap_interval.end = k - 1
            gap_intervals_list.append(
                gap_interval.copy_me())  # append rooted_longest_path_mid copy of gp_interval to the list gap_intervals_list
            gap_interval = GapInterval(seq_w)
    if not gap_interval.is_empty():  # handle terminal gap if any
        gap_interval.end = seq_len - 1
        gap_intervals_list.append(
            gap_interval.copy_me())  # append rooted_longest_path_mid copy of gp_interval to the list gap_intervals_list
    return gap_intervals_list
