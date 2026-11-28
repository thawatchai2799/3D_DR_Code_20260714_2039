# Verification scripts for the 3x3x3 DR Code

Repository: https://github.com/thawatchai2799/3D_DR_Code_20260714_2039

Reproduces every numerical and structural claim in

> T. Chomsiri and W. Sriphum,
> *A Three-Dimensional XOR-Parity Array Code Tolerating Any Lost Rod or Slab:
> Recoverability Criterion, Exact Enumeration, Symmetry Group, and Compact Template Storage*,
> submitted for publication, 2026.

## Requirements

Python 3.9 or later. All four verification scripts use the standard library only, so there is
nothing to install. (`make_figure_10.py`, which only redraws Figure 10 from `damage_results.csv`, needs matplotlib.)

## Run

```
./run_all.sh          # macOS / Linux
run_all.bat           # Windows
```

or individually

```
python3 verify_3d_recovery.py
python3 verify_3d_group.py
python3 verify_3d_round2.py
python3 verify_3d_damage.py
```

Combined runtime is about a minute. Each script compares every value it
computes against the figure quoted in the paper, prints `OK` or `MISMATCH`
for each, and exits with status 1 if anything fails to reproduce.

## Additional checks (`verify_3d_round2.py`)

`verify_3d_round2.py` adds the following checks without modifying the two
main scripts:

| check | paper |
|---|---|
| the non-role-balanced template of Corollary 1 recovers all 36 damage cases (erase-and-XOR) | Corollary 1 |
| 40 partitions into coordinate transversals when the role condition is dropped | Remark 1 |
| 27 parity transversals and 21 partitions for the canonical role pattern rho_0, and 21 for every one of the 24 patterns | Theorem 2 |
| the 21 partitions printed as the certificate of Appendix A | Appendix A |
| 24 Latin cubes = 12 Latin squares x 2 discordant symbol-shifts | Section II-B |
| the stabiliser of rho_0 has order 54 = 9 x 6 (sum-zero shifts x axis permutations), splits the 21 partitions into orbits of sizes 3 and 18, the three single-direction partitions are rows 1, 11, 21 of Table A1, and 141,120 = 20,160 + 120,960 | Proposition 2, Corollary 3 |
| every parity transversal of rho_0 is an affine line (nine in each of three directions), the 21 partitions split 3 + 18 by direction, and 21 equals the number of tilings of the 3x3x3 array by 1x1x3 rods (1 + 12 + 8) | Lemma 3, Theorem 2(b) |
| the canonical form (lexicographic minimum over the 1,296 images under G, and over the 48 images under O_h) is invariant on a sample, and its wall-clock cost per template is measured and printed together with the Python version and platform; about 1 ms under G and 0.03 ms under O_h in pure Python on a single core of a current x86-64 processor | Section VI-E |
| the 12 Latin squares of order 3 are the affine squares sx + ty + c, one orbit under the planar group of order 72 and three orbits of size 4 under D_4; the 72 Graeco-Latin pairs are those with (s', t') != +-(s, t) and form one free orbit | Lemma 4 |
| the 504 pairs (role pattern, partition) form two orbits under G x S_3 (sizes 72 and 432), so the templates form exactly two classes under G x S_3 x S_9, of sizes 72 x 9! and 432 x 9! | Corollary 4 |
| damage beyond the 36 designed cases, for every (role pattern, partition): two rods decodable in 162 of 351 pairs (135 coplanar + 27 others), rod + slab in 54 of 243, two slabs never, k random cells with probability C(9,k) 3^k / C(27,k) (100%, 92.3%, 77.5%, ... for k = 1, 2, 3, ...) | Section VI-H |

Composition convention: `verify_3d_group.py` composes permutations from left to
right (`compose(a, b)` applies `a` first and then `b`), which is the convention
stated in the paper and used by GAP; under this convention
`sigma_Rz sigma_Cx sigma_Rz^-1 = sigma_Cy^2`. Under right-to-left composition the
same identity reads `sigma_Rz sigma_Cx sigma_Rz^-1 = sigma_Cy`.

## Shaped-damage evaluation (`verify_3d_damage.py`)

`verify_3d_damage.py` performs the evaluation of Section VI-G and produces the data of
Figure 10. It compares three erasure codes of length 27 on geometric damage:

| code | decodability test |
|---|---|
| 3D-DR code (18 + 9, rate 2/3) | Lemma 1 (every parity triple loses at most one block), for all 504 (role pattern, partition) pairs of Theorem 2 |
| 3-D product of [3,2] single-parity codes (8 + 19, rate 8/27) | maximum-likelihood erasure decoding: erased columns of the parity-check matrix independent over GF(2) |
| any [27,18] MDS code, e.g. Reed-Solomon | at most 9 erasures |

Damage families: (A) scratches (axis-parallel and in-plane diagonal segments of 2 and 3 cells, space diagonals);
(B) delamination (2x2 and 2x3 patches of a slab, whole slabs, 2x2x2 blocks, two adjacent slabs);
(C) connected clusters of k = 2..12 cells grown by 6-neighbour adjacency (Monte Carlo, fixed seed, 10,000 per k);
(D) all k-subsets of cells for k <= 6 (exhaustive; equals C(9,k) 3^k / C(27,k) exactly).
Families A, B and D are exhaustive. Ten self-tests re-derive 504, the 36 designed cases, 162/351, 54/243, 0/36,
the rank-19 parity-check matrix of the product code and the closed form of family D before any result is printed.
The run takes about 15-30 s and writes `damage_results.csv`; `make_figure_10.py` redraws `figures/Figure_10_damage.png` from it.

## Relation to `DR27.py`

`DR27.py` is the original role-pattern enumerator for the 3x3x3 DR Code. It
works at the *role level* only: it enumerates the 24 role patterns (Latin cubes
of order 3) in which every axis-parallel line carries one A-block, one B-block
and one C-block. That condition alone does not guarantee XOR recoverability.
Recovery depends on the nine parity triples `G_r = {A_r, B_r, C_r}`: a line
labelled `A0, B0, C0` is role-balanced yet destroys the whole of `G_0` when
erased. The paper therefore works with the labelled-block model, and the
verification scripts in this repository implement that model.

| | role-level model (`DR27.py`) | labelled-block model (the paper) |
|---|---|---|
| recoverability condition | every line carries each role once | the parity index is a bijection onto 0..8 on each of the nine slabs (Theorem 1) |
| recoverable templates | 24 x (9!)^3 = 1,146,833,420,156,928,000 | 24 x 21 x 9! = **182,891,520** (Theorem 2) |
| orbits under the symmetry group | 884,902,330,368,000 | **141,120** (Theorem 5) |
| storage, flat index | 62 bits | **28 bits** |
| verification of recovery | inferred from the combinatorics | every rod and slab erased and decoded |
| script | `DR27.py` (role patterns only) | `verify_3d_recovery.py`, `verify_3d_group.py`, `verify_3d_round2.py` |

The role-level results are common to both models: there are 24 role patterns,
the symmetry group is the semi-direct product `(C3 x C3 x C3) : O_h` of order
1,296, and the 24 role patterns form a single orbit with stabiliser of order 54.

`DR27.py` is kept in the repository for the record. It enumerates the 24 role
patterns correctly, but it does not test recoverability and its count of
`24 x (9!)^3` full templates is not a count of recoverable templates and should
not be cited as one.

## What each script checks

### `verify_3d_recovery.py`

The erasure model and the enumeration against it.

- **Part 1** builds a template from the role pattern of Figure 2, relabels one
  line `A0, B0, C0`, erases each of the 36 damage cases and runs the decoder:
  16 of 27 rods and 0 of 9 slabs decode. This is the counterexample of
  Corollary 1.
- **Part 2** checks criterion (2) of Theorem 1 against the decoder on 4,000
  random templates: the two agree on every one.
- **Part 3** constructs an explicit DR-recoverable template, prints it, erases
  each of the 36 damage cases and decodes them all.
- **Part 4** samples 20,000 templates that satisfy the role-level condition only and
  finds none that decodes all 36 cases (a sanity check; the paper quotes only the
  exact fraction 1.6 x 10^-10).
- **Part 5** counts the DR-recoverable templates by two unrelated methods,
  exact cover by parity transversals and a cell-pairing search, both giving
  21 partitions per role pattern and hence `24 x 21 x 9! = 182,891,520`, and
  confirms the 27 transversals and 21 partitions for every one of the 24 role
  patterns.
- **Part 5** also counts the larger set of Remark 1, templates that satisfy
  criterion (2) alone with no role condition: 40 partitions, hence
  40 x 9! x 6^9 = 146,279,772,979,200, recorded for comparison.
- **Part 6** verifies that the group of order 1,296 permutes the slabs, that
  the orbit of the explicit template has size 1,296, and that the orbit count
  is 141,120.
- **Part 7** reproduces every storage figure of Section VI-A.

### `verify_3d_group.py`

The role-level and group-theoretic results.

- **Part 1** enumerates the 24 role patterns by Algorithm 1 and checks the
  27 lines, 9 slabs and the two-slabs-per-rod fact.
- **Part 2** checks that the coordinate formula printed in the paper for each
  of the nine generators matches the permutation it implements, and that the
  orders are 4, 2 and 3.
- **Part 3** builds `G` by breadth-first closure and confirms `|G| = 1,296`,
  `|O_h| = 48`, `|N| = 27` and the element orders of the rotation subgroup.
- **Part 4** verifies the hypotheses of the internal semi-direct-product
  theorem, the conjugation identity `sigma_Rz sigma_Cx sigma_Rz^-1 = sigma_Cy^2`,
  and that `O_h -> Aut(N)` is injective.
- **Part 5** recomputes all six rows of Table 2.
- **Part 6** verifies the single orbit and the stabiliser of order 54.
- **Part 7** prints the fixed-point distribution `0: 1,113  6: 152  12: 30
  24: 1`, the weighted sum 1,296, and the Burnside orbit count 1.
- **Part 8** reproduces the remaining arithmetic quoted in Sections 2 and 6.

## Files

| file | purpose |
|---|---|
| `verify_3d_recovery.py` | erasure model, decoder, enumeration, orbits, storage |
| `verify_3d_group.py` | role patterns, generators, group structure, Table 2, Burnside |
| `DR27.py` | the original role-pattern enumerator (role level only), kept for the record |
| `verify_3d_round2.py` | additional checks: Corollary 1 template, 40 partitions of Remark 1, 27/21 for every role pattern, Appendix A certificate, 24 = 12 x 2, stabiliser of order 54 and the 3 + 18 orbit split (Proposition 2), transversals = affine lines and the rod-tiling count 21 (Lemma 3, Theorem 2(b)), measured cost of the canonical form (Section VI-E), Lemma 4, Corollary 4 and the damage statistics of Section VI-H |
| `verify_3d_damage.py` | shaped-damage evaluation of Section VI-G: scratches, delamination, connected clusters and all k-subsets, for the 3D-DR code (all 504 templates), the 3-D product code and an MDS code; writes `damage_results.csv` |
| `make_figure_10.py` | redraws Figure 10 from `damage_results.csv` (matplotlib) |
| `damage_results.csv` | output of `verify_3d_damage.py` as submitted |
| `run_all.sh`, `run_all.bat` | run the verification scripts in order |
| `figures/` | the ten figures of the paper, each as a 600-dpi PNG and as a PDF (Figures 5, 6, 9 and 10 are vector) |
| `requirements.txt` | records that there are no dependencies |
| `LICENSE` | MIT |
| `README.md` | this document |

## Figures

The `figures/` directory holds the ten figures of the submitted manuscript, named `Figure_01_cube` to `Figure_10_damage`.
Every figure is provided as a 600-dpi PNG, identical to the image embedded in the
manuscript, and as a PDF; Figures 5, 6 and 9 are vector PDFs produced by
matplotlib (as are Figures 8 and 10), the others are the PNG embedded losslessly. Figures 5 and 6 were
redrawn for the submitted version so that all block diagrams share one
style (role colours A blue, B red, C green; erased blocks grey); their content
is unchanged.

## Licence

MIT. See `LICENSE`.
