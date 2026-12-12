"""Shared test helpers: brute-force wSoP, random alignments and edge cases."""
import random

ALPHABET = 'ARNDCQEGHILKMFPSTWYVBZX'
MODELS = [('BLOSUM50', -10, -0.5), ('BLOSUM62', -11, -1)]
RANDOM_CASES = 3000
TOL = 1e-9


def brute_force_components(sp, alignment: list[str], w: list[float] = None) -> tuple[float, float, float]:
    """Returns the weighted (substitution score, gap positions, gap openings) summed over all pairs."""
    n = len(alignment)
    w = w if w is not None else [1] * n
    subs = gap_e = gap_o = 0
    for i in range(n):
        for j in range(i + 1, n):
            kept = [(a, b) for a, b in zip(alignment[i], alignment[j]) if not (a == '-' and b == '-')]
            seq_i = [a for a, _ in kept]
            seq_j = [b for _, b in kept]
            pair_w = w[i] * w[j]
            for a, b in kept:
                if a != '-' and b != '-':
                    subs += sp.subst(a, b) * pair_w
            for seq in (seq_i, seq_j):
                gap_e += seq.count('-') * pair_w
                gap_o += sum(1 for k, c in enumerate(seq) if c == '-' and (k == 0 or seq[k - 1] != '-')) * pair_w
    return subs, gap_e, gap_o


def brute_force_sp(sp, alignment: list[str], ge_cost: float, go_cost: float, w: list[float] = None) -> float:
    subs, gap_e, gap_o = brute_force_components(sp, alignment, w)
    return subs + gap_e * ge_cost + gap_o * go_cost


def random_alignment(rnd: random.Random) -> list[str]:
    n = rnd.randint(1, 9)
    seq_len = rnd.randint(1, 25)
    gap_prob = rnd.choice([0, 0.1, 0.3, 0.6, 0.9])
    return [''.join('-' if rnd.random() < gap_prob else rnd.choice(ALPHABET) for _ in range(seq_len))
            for _ in range(n)]


# alignments covering the cases the gap-opening sweep must handle
EDGE_CASES = [
    ['ARND', 'ARNE', 'CRND'],  # no gaps
    ['AR-D', 'ARNE', 'CRND'],  # internal gap
    ['-RND', 'ARNE', 'CRND'],  # leading gap
    ['ARN-', 'ARNE', 'CRND'],  # trailing gap
    ['A--D', 'A-ND', 'AR-D'],  # overlapping gap intervals
    ['A---D', 'A-N-D', 'ARNDD'],  # gap interval covering another one
    ['AR--', 'A--D', '--ND'],  # adjacent gaps in different sequences
    ['A-D', 'A-D', 'A-D'],  # all-gap column
    ['----', 'ARND', 'AR-D'],  # all-gap sequence
    ['----', '----'],  # only gaps
    ['A-R-N', 'ARNDC'],  # several gap intervals in one sequence
    ['ARND'],  # single sequence
    ['BZX*', 'ARND', 'ZZ-X'],  # ambiguity codes
]
