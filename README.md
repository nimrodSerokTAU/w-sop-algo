# w-sop-algo

Algorithms for computing the **weighted sum-of-pairs (wSoP) score** of a multiple sequence alignment (MSA).

The classic sum-of-pairs (SoP) score sums the pairwise alignment score of every pair of sequences. In the
weighted version each sequence `i` has a weight `w_i`, and the pair `(i, j)` contributes `w_i * w_j` times its
pairwise score:

```
wSoP(A, w) = sum over i < j of  w_i * w_j * S(A_i, A_j)
```

Weights let closely related sequences count less, so that a group of near-duplicates does not dominate the
score. With all weights equal to 1, wSoP is the ordinary SoP.

## Scoring model

The pairwise score `S(A_i, A_j)` is computed on the pairwise alignment that two rows of the MSA induce. Columns
where both sequences have a gap are removed. Then:

- a pair of residues scores its substitution-matrix entry (BLOSUM50 or BLOSUM62, shipped in `w_sop/data/`);
- every gap position scores `ge_cost` (gap extension);
- every maximal run of gaps also scores `go_cost` (gap opening) once, so a gap of length `L` costs
  `go_cost + L * ge_cost` (affine gaps);
- terminal gaps are scored like internal gaps.

Scores are similarities: higher is better, and gap costs are given as negative numbers.
Letters missing from the matrix are scored as `*`.

The model is set with an `EvoModel`:

```python
EvoModel(go_cost=-10, ge_cost=-0.5, matrix_file_name='BLOSUM62')
```

## The four implementations

Each algorithm has its own module in `src/w_sop/sop/`.

| Module | Class / method | What it computes | Time |
|---|---|---|---|
| `naive.py` | `NaiveSPScore.compute_naive_sp_score` | wSoP, pair by pair (the reference definition) | O(n² L) |
| `ranwez.py` | `OrigSPScore.compute_orig_efficient_sp` | Unweighted SoP, Ranwez's linear-time algorithm | O(L (n + k²)) |
| `efficient.py` | `SPScore.compute_efficient_w_sp` | wSoP, Ranwez's algorithm extended to weights | O(L (n + k²)) |
| `intergroup.py` | `IntergroupSPScore.compute_efficient_intergroup_w_sp` | wSoP between two groups of an alignment, for iterative refinement | O(L (n₁ + n₂ + k₁ k₂)) |

`n` is the number of sequences, `L` the alignment length, `k` the number of different letters in a column.
The gap-opening parts also add the total gap length.

### Naive wSoP: `sop/naive.py`

Builds the induced pairwise alignment of every pair and scores it directly. It is slow, but it follows the
definition, so it is the reference the efficient versions are checked against. It can score several weight
vectors in one pass (`seq_w_options`), and `compute_naive_sp_score_per_col` splits the score by column into
substitution, gap-opening and gap-extension parts.

### Original SoP (Ranwez): `sop/ranwez.py`

The unweighted, linear-time algorithm of:

> Ranwez V. 2016. *Two Simple and Efficient Algorithms to Compute the SP-Score Objective Function of a
> Multiple Sequence Alignment.* PLoS One 11:e0160043.

It works in two parts:

- **Substitutions and gap extensions**, column by column from a letter histogram. A column with `c_a` copies
  of letter `a` contributes `M(a,a) * c_a (c_a - 1) / 2` and `M(a,b) * c_a * c_b`.
- **Gap openings**, from a sweep over the gap intervals of all sequences. A gap interval of one sequence
  costs an opening in every pair except those where the other sequence has a gap interval that covers it
  completely.

### Efficient wSoP: `sop/efficient.py`

Ranwez's two parts with weights:

- `compute_w_sp_s_and_sp_ge`: the histogram holds the sum `Σw` and the sum of squares `Σw²` of each letter's
  weights. Pairs of the same letter contribute `M(a,a) * ((Σw_a)² - Σw_a²) / 2`, and pairs of different
  letters `M(a,b) * Σw_a * Σw_b`.
- `compute_w_sp_gap_open`: the same sweep, with each gap interval carrying its sequence's weight. A gap
  interval `g` costs `go_cost * w(g) * (W - weight of the intervals covering g)`, where `W` is the sum of all
  weights.

`compute_efficient_w_sp` returns their sum. It equals the naive wSoP up to floating-point rounding.

### Efficient intergroup wSoP: `sop/intergroup.py`

Iterative refinement (as in MAFFT's FFT-NS-i) splits the alignment into two groups along a guide-tree branch,
realigns the two groups, and keeps the new alignment if the score between the groups did not get worse. Only
pairs with one sequence from each group are scored:

```
intergroup wSoP = sum over i in group 1, j in group 2 of  w_i * w_j * S(A_i, A_j)
               = wSoP(group 1 + group 2) - wSoP(group 1) - wSoP(group 2)
```

MAFFT computes this pair by pair (`intergroup_score` in `mltaln9.c`), in O(n₁ n₂ L). This version adapts the
efficient wSoP to two groups:

- **Substitutions and gap extensions:** one weighted histogram per group per column. The column score is
  `Σ_a Σ_b score(a, b) * Σw₁[a] * Σw₂[b]`. No pair joins a sequence with itself, so no `Σw²` correction is
  needed.
- **Gap openings:** a gap interval of group 1 is checked only against the intervals of group 2 that cover it,
  and the other way round.

Groups must be parts of one alignment; sequences of different lengths raise `ValueError`. With `ge_cost = 0`
the score is exactly MAFFT's `intergroup_score`.

## Installation

Requires Python 3.12 or later; there are no runtime dependencies. From the repository root:

```
pip install -e ".[test]"
```

This installs the `w_sop` package in editable mode, together with pytest.

## Usage

```python
from w_sop import EvoModel, IntergroupSPScore, NaiveSPScore, OrigSPScore, SPScore

model = EvoModel(go_cost=-10, ge_cost=-0.5, matrix_file_name='BLOSUM62')
alignment = ['ARND-CHI',
             'AR--ECHI',
             'A-NDECHI',
             'ARNDEC--']
w = [0.4, 0.4, 1.0, 1.2]

NaiveSPScore(model).compute_naive_sp_score(alignment, [w])[0]  # naive wSoP
SPScore(model).compute_efficient_w_sp(alignment, w)            # efficient wSoP, same value
OrigSPScore(model).compute_orig_efficient_sp(alignment)         # unweighted SoP (Ranwez)

# score between the first two sequences and the last two
IntergroupSPScore(model).compute_efficient_intergroup_w_sp(alignment[:2], alignment[2:], w[:2], w[2:])
```

## Project layout

```
pyproject.toml             package metadata, dependencies and pytest settings
src/w_sop/                 the package
  __init__.py              exports EvoModel and the four scorers
  sop/
    naive.py               naive wSoP
    ranwez.py              Ranwez's unweighted SoP (and its gap interval class)
    efficient.py           efficient wSoP
    intergroup.py          efficient wSoP between two groups
  evo_model.py             scoring model: gap opening, gap extension, matrix name
  gap_interval.py          weighted gap interval and compute_gap_intervals (shared by the weighted versions)
  matrix.py                reading substitution matrices (load_matrix)
  data/                    BLOSUM50 and BLOSUM62 matrices
  msa.py                   MSA container with FASTA read/write
  tree/                    tree code for tree-based sequence weights (not used by the scorers yet)
    node.py                tree node
    newick.py              Newick parsing and writing
    distances.py           p-distance and Kimura distance between aligned sequences
tests/
  conftest.py              the `model` fixture: every scorer for each scoring model
  helpers.py               brute-force SoP, random alignments, edge cases
  test_*.py                one file per algorithm, plus hand-checked examples
```

## Tests

From the repository root:

```
pytest
```

pytest runs the files in `tests/`. Its settings in `pyproject.toml` put `src/` on the import path, so the tests
also run without installing the package.

- `test_naive.py`, `test_ranwez.py`, `test_efficient.py`: check each implementation against a brute-force
  pairwise computation (`helpers.py`). They run on edge cases (leading, trailing, overlapping and covering
  gaps, all-gap columns and sequences, ambiguity codes) and thousands of random alignments with BLOSUM50 and
  BLOSUM62. They also check that:
  - the implementations agree with each other;
  - unit weights give Ranwez's score;
  - scaling the weights by `α` scales wSoP by `α²`;
  - several weight options score like one at a time;
  - the per-column naive scores add up to the total.
- `test_intergroup.py`: checks the intergroup wSoP against a brute force over cross-group pairs, against
  `wSoP(all) - wSoP(group 1) - wSoP(group 2)`, and (with `ge_cost = 0`) against a port of MAFFT's
  `intergroup_score`. It also checks symmetry, empty groups and rejection of unaligned groups.
- `test_hand_checked.py`: small hand-checked alignments with known scores.
