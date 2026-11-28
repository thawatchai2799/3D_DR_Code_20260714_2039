#!/usr/bin/env python3
"""
verify_3d_damage.py -- shaped-damage experiment for the 3x3x3 DR code.

Compares three erasure codes of length 27 on geometric damage patterns:
  * 3D-DR code   : 18 data + 9 parity blocks, nine XOR parity triples (this paper).
                   An erased set E is decodable iff every parity triple loses at most one block (Lemma 1).
                   Evaluated for ALL DR-recoverable templates up to labelling, i.e. all 504 pairs
                   (role pattern, partition into parity transversals) of Theorem 2.
  * PROD [3,2]^3 : 3-D product of single-parity codes, 8 data + 19 parity, min distance 8.
                   Decodable iff the erased columns of the parity-check matrix are linearly independent over GF(2)
                   (maximum-likelihood erasure decoding, which is optimal).
  * RS [27,18]   : any MDS code of the same length and rate; decodable iff |E| <= 9.

Damage families (all exhaustive except the clustered dropout, which is Monte Carlo with a fixed seed):
  A. scratches   : axis-parallel segments of length 2 and 3 (rods), in-plane diagonal segments of length 2 and 3,
                   space diagonals of length 3.
  B. delamination: 2x2 and 2x3 sub-rectangles of a slab, a whole slab (3x3), a 2x2x2 block, two adjacent slabs (3x3x2).
  C. clustered voxel dropout: connected clusters of k cells grown from a random seed by 6-neighbour adjacency, k = 2..12.
  D. all k-subsets of cells, k = 2..6, exhaustive (baseline; equals the closed form C(9,k) 3^k / C(27,k) of Section VI-G).

Standard library only. Python 3.9+.  Run:  python3 verify_3d_damage.py          (full run, a few minutes)
                                         python3 verify_3d_damage.py --quick  (fewer Monte Carlo samples)
Writes damage_results.csv next to the script and prints the same table.
All self-tests must print PASS; the script aborts otherwise.
"""
import argparse, csv, itertools, math, os, random, sys, time

# ----------------------------------------------------------------------------------------------- geometry
CELLS = [(x, y, z) for x in range(3) for y in range(3) for z in range(3)]
IDX = {c: i for i, c in enumerate(CELLS)}          # cell -> bit position 0..26
def mask(cells):
    m = 0
    for c in cells: m |= 1 << IDX[c]
    return m
def popcount(m): return bin(m).count('1')

# the 27 axis-parallel lines (rods) and the 9 slabs
LINES = []
for axis in range(3):
    for a in range(3):
        for b in range(3):
            line = []
            for t in range(3):
                c = [a, b]; c.insert(axis, t); line.append(tuple(c))
            LINES.append(tuple(line))
SLABS = []
for axis in range(3):
    for v in range(3):
        SLABS.append(tuple(c for c in CELLS if c[axis] == v))
assert len(LINES) == 27 and len(SLABS) == 9
ROD_MASKS = [mask(l) for l in LINES]; SLAB_MASKS = [mask(s) for s in SLABS]

# ----------------------------------------------------------------------------------------------- 3D-DR templates
def latin_squares():
    out = []
    for rows in itertools.product(itertools.permutations(range(3)), repeat=3):
        if all(len({rows[i][j] for i in range(3)}) == 3 for j in range(3)):
            out.append(rows)
    return out
def role_patterns():
    """the 24 Latin cubes of order 3: (L0, eps) with layers L0, L0+eps, L0+2eps (Section II-B)"""
    pats = []
    for L0 in latin_squares():
        for eps in (1, 2):
            rho = {}
            for (x, y, z) in CELLS: rho[(x, y, z)] = (L0[y][x] + eps * z) % 3
            pats.append(rho)
    # verify: every axis-parallel line carries the three roles
    for rho in pats:
        for line in LINES: assert {rho[c] for c in line} == {0, 1, 2}
    return pats
def transversals(rho):
    """triples of cells with pairwise distinct x, y, z and pairwise distinct roles (Lemma 2)"""
    out = []
    for t in itertools.combinations(CELLS, 3):
        if all(len({c[i] for c in t}) == 3 for i in range(3)) and len({rho[c] for c in t}) == 3:
            out.append(t)
    return out
def exact_covers(trans):
    """all partitions of the 27 cells into 9 transversals (Algorithm X, simple recursion)"""
    by_cell = {c: [t for t in trans if c in t] for c in CELLS}
    res = []
    def rec(uncovered, chosen):
        if not uncovered: res.append(tuple(chosen)); return
        c = min(uncovered, key=lambda c: sum(1 for t in by_cell[c] if all(x in uncovered for x in t)))
        for t in by_cell[c]:
            if all(x in uncovered for x in t):
                rec(uncovered - set(t), chosen + [t])
    rec(set(CELLS), []); return res
def build_templates():
    pairs = []       # (rho_index, partition) for all 504 pairs
    for ri, rho in enumerate(role_patterns()):
        tr = transversals(rho); assert len(tr) == 27, len(tr)
        parts = exact_covers(tr); assert len(parts) == 21, len(parts)
        for P in parts: pairs.append((ri, P))
    assert len(pairs) == 504
    # decodability depends only on the partition; group identical partitions and keep multiplicities
    groups = {}
    for ri, P in pairs:
        key = frozenset(frozenset(t) for t in P)
        groups.setdefault(key, []).append(ri)
    templates = []   # (triple masks, multiplicity)
    for key, ris in groups.items():
        templates.append(([mask(t) for t in key], len(ris)))
    assert sum(m for _, m in templates) == 504
    return templates

# ----------------------------------------------------------------------------------------------- decoders
def dr_decodable(E, triples):
    """Lemma 1: every parity triple loses at most one block"""
    for t in triples:
        if popcount(E & t) > 1: return False
    return True
def gf2_independent(vectors):
    """columns (ints) linearly independent over GF(2)?  Gaussian elimination on bit vectors"""
    basis = []
    for v in vectors:
        for b in basis:
            v = min(v, v ^ b)
        if v == 0: return False
        basis.append(v)
    return True
def dr_decodable_rank(E, triples):
    """same question by the generic rank criterion (cross-check of Lemma 1)"""
    cols = []
    for i in range(27):
        if E >> i & 1:
            col = 0
            for j, t in enumerate(triples):
                if t >> i & 1: col |= 1 << j
            cols.append(col)
    return gf2_independent(cols)
# product code: parity-check row per line; column of a cell = set of lines through it
PROD_COL = [0] * 27
for j, l in enumerate(LINES):
    for c in l: PROD_COL[IDX[c]] |= 1 << j
def prod_decodable(E):
    return gf2_independent([PROD_COL[i] for i in range(27) if E >> i & 1])
def rs_decodable(E): return popcount(E) <= 9

# ----------------------------------------------------------------------------------------------- damage families
def cells_of(m): return [CELLS[i] for i in range(27) if m >> i & 1]
def segments_axis(L):
    out = set()
    for line in LINES:
        for s in range(0, 4 - L): out.add(mask(line[s:s + L]))
    return sorted(out)
def in_plane_diagonals(L):
    out = set()
    for slab in SLABS:
        # coordinates within the slab: the two free axes
        axis = [i for i in range(3) if len({c[i] for c in slab}) == 3]
        grid = {(c[axis[0]], c[axis[1]]): c for c in slab}
        for (u, v), c in grid.items():
            for du, dv in ((1, 1), (1, -1)):
                seg = [grid.get((u + k * du, v + k * dv)) for k in range(L)]
                if all(seg): out.add(mask(seg))
    return sorted(out)
def space_diagonals():
    out = set()
    for sx, sy, sz in itertools.product((1, -1), repeat=3):
        start = tuple(0 if s == 1 else 2 for s in (sx, sy, sz))
        out.add(mask([(start[0] + k * sx, start[1] + k * sy, start[2] + k * sz) for k in range(3)]))
    return sorted(out)
def sub_rectangles(a, b):
    """a x b sub-rectangles of a slab (both orientations), as masks"""
    out = set()
    for slab in SLABS:
        axis = [i for i in range(3) if len({c[i] for c in slab}) == 3]
        grid = {(c[axis[0]], c[axis[1]]): c for c in slab}
        for (p, q) in ((a, b), (b, a)):
            for u0 in range(0, 4 - p):
                for v0 in range(0, 4 - q):
                    out.add(mask([grid[(u, v)] for u in range(u0, u0 + p) for v in range(v0, v0 + q)]))
    return sorted(out)
def blocks(dx, dy, dz):
    out = set()
    for x0 in range(4 - dx):
        for y0 in range(4 - dy):
            for z0 in range(4 - dz):
                out.add(mask([(x, y, z) for x in range(x0, x0 + dx) for y in range(y0, y0 + dy) for z in range(z0, z0 + dz)]))
    return sorted(out)
def two_adjacent_slabs():
    out = set()
    for axis in range(3):
        for v in range(2):
            out.add(mask([c for c in CELLS if c[axis] in (v, v + 1)]))
    return sorted(out)
NEIGH = {c: [n for n in CELLS if sum(abs(a - b) for a, b in zip(c, n)) == 1] for c in CELLS}
def random_cluster(k, rng):
    """connected set of k cells: seed uniformly, then repeatedly add a uniformly random boundary neighbour"""
    cur = {rng.choice(CELLS)}
    while len(cur) < k:
        boundary = sorted({n for c in cur for n in NEIGH[c] if n not in cur})
        cur.add(rng.choice(boundary))
    return mask(cur)
def random_cells(k, rng): return mask(rng.sample(CELLS, k))

# ----------------------------------------------------------------------------------------------- evaluation
def evaluate(family, label, masks, templates, weights=None):
    """returns dict with decodable fractions: DR min/mean/max over the 504 templates, PROD, RS"""
    n = len(masks)
    dr_frac = []; wsum = 0.0; wmean = 0.0
    for triples, mult in templates:
        ok = sum(1 for E in masks if dr_decodable(E, triples))
        f = ok / n; dr_frac.append(f); wsum += mult; wmean += mult * f
    prod = sum(1 for E in masks if prod_decodable(E)) / n
    rs = sum(1 for E in masks if rs_decodable(E)) / n
    size = sorted({popcount(E) for E in masks})
    return dict(family=family, damage=label, cells=('/'.join(map(str, size))), patterns=n,
                dr_min=min(dr_frac), dr_mean=wmean / wsum, dr_max=max(dr_frac), prod=prod, rs=rs)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--quick', action='store_true'); ap.add_argument('--seed', type=int, default=20260729)
    args = ap.parse_args()
    N = 2000 if args.quick else 10000
    t0 = time.time()
    print('verify_3d_damage.py  (seed %d, %d Monte Carlo samples per cluster size, Python %s)' % (args.seed, N, sys.version.split()[0])); print()

    # ---- self-tests
    templates = build_templates()
    print('[self-test] 24 role patterns x 21 partitions = 504 pairs; %d distinct partitions' % len(templates), 'PASS')
    for triples, _ in templates:
        assert sorted(popcount(t) for t in triples) == [3] * 9 and sum(triples) == (1 << 27) - 1
    print('[self-test] every partition covers the 27 cells by nine triples', 'PASS')
    for triples, _ in templates:
        for E in ROD_MASKS + SLAB_MASKS: assert dr_decodable(E, triples)
    print('[self-test] all 36 designed damage cases decodable for every template (Theorem 1)', 'PASS')
    pairs_rod = [a | b for a, b in itertools.combinations(ROD_MASKS, 2)]
    rod_slab = [a | b for a in ROD_MASKS for b in SLAB_MASKS]
    slab_pairs = [a | b for a, b in itertools.combinations(SLAB_MASKS, 2)]
    for triples, _ in templates:
        assert sum(dr_decodable(E, triples) for E in pairs_rod) == 162 and len(pairs_rod) == 351
        assert sum(dr_decodable(E, triples) for E in rod_slab) == 54 and len(rod_slab) == 243
        assert sum(dr_decodable(E, triples) for E in slab_pairs) == 0
    print('[self-test] two rods 162/351, rod+slab 54/243, two slabs 0/36 for every template (Section VI-G)', 'PASS')
    rng = random.Random(1)
    for _ in range(3000):
        E = random_cells(rng.randint(1, 12), rng)
        for triples, _ in templates[:5]: assert dr_decodable(E, triples) == dr_decodable_rank(E, triples)
    print('[self-test] Lemma 1 criterion == GF(2) rank criterion on random erasure sets', 'PASS')
    assert len({c for c in PROD_COL}) == 27 and all(popcount(c) == 3 for c in PROD_COL)
    # rank of the product-code parity-check matrix is 19 (27 - 8 data cells)
    rows = [0] * 27
    for i in range(27):
        for j in range(27):
            if PROD_COL[i] >> j & 1: rows[j] |= 1 << i
    basis = []
    for v in rows:
        for b in basis: v = min(v, v ^ b)
        if v: basis.append(v)
    assert len(basis) == 19
    assert all(prod_decodable(1 << i) for i in range(27))
    assert all(prod_decodable(E) for E in blocks(1, 1, 3))          # a rod: three erasures, decodable
    assert not any(prod_decodable(E) for E in blocks(2, 2, 2))     # the 2x2x2 block is a codeword support
    # any 7 cells decodable for the product code (minimum distance 8): sample
    for _ in range(2000):
        assert prod_decodable(random_cells(7, rng))
    print('[self-test] product code: rank 19, single/rod erasures decodable, 2x2x2 block not, random 7-sets decodable', 'PASS')
    # closed form for uniform random k cells
    rng = random.Random(args.seed)
    for k in (2, 3, 5):
        ms = [random_cells(k, rng) for _ in range(N)]
        emp = sum(dr_decodable(E, templates[0][0]) for E in ms) / N
        exact = math.comb(9, k) * 3 ** k / math.comb(27, k)
        assert abs(emp - exact) < 0.03, (k, emp, exact)
    print('[self-test] uniform random k cells agree with C(9,k) 3^k / C(27,k) within 3 points', 'PASS'); print()

    # ---- experiment
    rows = []
    rows.append(evaluate('A scratch', 'axis-parallel segment, 2 cells', segments_axis(2), templates))
    rows.append(evaluate('A scratch', 'axis-parallel rod, 3 cells', segments_axis(3), templates))
    rows.append(evaluate('A scratch', 'in-plane diagonal, 2 cells', in_plane_diagonals(2), templates))
    rows.append(evaluate('A scratch', 'in-plane diagonal, 3 cells', in_plane_diagonals(3), templates))
    rows.append(evaluate('A scratch', 'space diagonal, 3 cells', space_diagonals(), templates))
    rows.append(evaluate('B delamination', '2x2 patch of a slab', sub_rectangles(2, 2), templates))
    rows.append(evaluate('B delamination', '2x3 patch of a slab', sub_rectangles(2, 3), templates))
    rows.append(evaluate('B delamination', 'whole slab (3x3)', SLAB_MASKS, templates))
    rows.append(evaluate('B delamination', '2x2x2 block', blocks(2, 2, 2), templates))
    rows.append(evaluate('B delamination', 'two adjacent slabs (3x3x2)', two_adjacent_slabs(), templates))
    rng = random.Random(args.seed)
    for k in range(2, 13):
        ms = [random_cluster(k, rng) for _ in range(N)]
        rows.append(evaluate('C cluster', 'connected cluster, %d cells' % k, ms, templates))
    for k in (2, 3, 4, 5, 6):          # exhaustive: every k-subset of the 27 cells
        ms = [mask(t) for t in itertools.combinations(CELLS, k)]
        r = evaluate('D uniform', 'all %d-subsets of cells' % k, ms, templates)
        r['closed_form'] = math.comb(9, k) * 3 ** k / math.comb(27, k)
        assert abs(r['dr_min'] - r['closed_form']) < 1e-12 and abs(r['dr_max'] - r['closed_form']) < 1e-12, k
        rows.append(r)
    print('[self-test] exhaustive k-subsets, k = 2..6: decodable fraction equals C(9,k) 3^k / C(27,k) exactly for every template PASS')

    # ---- cross-check: every exhaustive family, every template, Lemma 1 == GF(2) rank criterion
    fams = [segments_axis(2), segments_axis(3), in_plane_diagonals(2), in_plane_diagonals(3), space_diagonals(),
            sub_rectangles(2, 2), sub_rectangles(2, 3), SLAB_MASKS, blocks(2, 2, 2), two_adjacent_slabs()]
    for ms in fams:
        for triples, _ in templates:
            for E in ms: assert dr_decodable(E, triples) == dr_decodable_rank(E, triples)
    print('[self-test] families A-B: Lemma 1 == rank criterion for every pattern and every template', 'PASS')
    assert all(popcount(E) <= 9 or not dr_decodable(E, templates[0][0]) for E in [random_cluster(k, random.Random(k)) for k in range(10, 13) for _ in range(50)])
    print('[self-test] no erasure set of more than 9 cells is decodable by the 3D-DR code (pigeonhole on nine triples)', 'PASS'); print()
    # ---- output
    hdr = ['family', 'damage', 'cells', 'patterns', 'dr_min', 'dr_mean', 'dr_max', 'prod', 'rs', 'closed_form']
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'damage_results.csv')
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=hdr); w.writeheader()
        for r in rows: w.writerow({k: (('%.4f' % v) if isinstance(v, float) else v) for k, v in r.items()})
    print('%-16s %-32s %-6s %8s | %7s %7s %7s | %7s %7s | %s' % ('family', 'damage', 'cells', 'patterns', 'DR min', 'DR mean', 'DR max', 'PROD', 'RS', 'closed form'))
    for r in rows:
        print('%-16s %-32s %-6s %8d | %6.1f%% %6.1f%% %6.1f%% | %6.1f%% %6.1f%% | %s' % (
            r['family'], r['damage'], r['cells'], r['patterns'], 100 * r['dr_min'], 100 * r['dr_mean'], 100 * r['dr_max'],
            100 * r['prod'], 100 * r['rs'], ('%.1f%%' % (100 * r['closed_form'])) if 'closed_form' in r else ''))
    print(); print('DR min/mean/max are taken over the 504 (role pattern, partition) pairs of Theorem 2 (mean weighted by multiplicity).')
    print('written', out, ' elapsed %.1f s' % (time.time() - t0))

if __name__ == '__main__':
    main()
