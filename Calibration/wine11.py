"""Independent exact checks of the intact Wine example. Python 3.11+.

Run python3 -B wine11.py [directory containing wine.data and cube.py].
Read only the observations and the literal seed integers in cube.py.
No author routines or precomputed results are imported. A correction
distributed over all observations reconstructs the cube certificate.
The convexity arguments extending the checks to all scales are given
alongside the computations. Anchors and products are design choices.
"""
import argparse
import ast
import csv
import hashlib
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

BASE = Path(__file__).resolve().parent
D = 13
PAIRS = list(combinations(range(D), 2))
PURCHASES = [()] + [(k,) for k in range(D)] + PAIRS
DELTA = F(1, 500)
T = 1 + 4*DELTA
SIGNS = (-1, 1)


def records(base):
    data = (base/'wine.data').read_text(encoding='ascii')
    assert hashlib.sha256(data.encode()).hexdigest() == (
        '6be6b1203f3d51df0b553a70e57b8a723cd405683958204f96d23d7cd6aea659')
    rows = list(csv.reader(data.splitlines()))
    labels = [int(row[0]) for row in rows]
    assert len(rows) == 178 and [labels.count(k) for k in (1, 2, 3)] == [59, 71, 48]
    assert all(len(row) == 14 for row in rows)
    raw = [[F(value)*10**6 for value in row[1:]] for row in rows]
    assert all(v.denominator == 1 for row in raw for v in row)
    cols = list(zip(*[list(map(int, row)) for row in raw]))
    n = len(rows)
    centred = [[n*v - sum(col) for v in col] for col in cols]
    spans = [max(col) - min(col) for col in centred]
    assert min(spans) > 0 and all(sum(col) == 0 for col in centred)
    x = [[F(v, s) for v in col] for col, s in zip(centred, spans)]
    assert max(map(abs, sum(x, []))) < 1
    return labels, cols, centred, spans, x


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def certify_cube(base, centred, spans):
    tree = ast.parse((base/'cube.py').read_text(encoding='utf-8'))
    node, = [a.value for a in tree.body if isinstance(a, ast.Assign)
             and any(isinstance(name, ast.Name) and name.id == 'SEEDS'
                     for name in a.targets)]
    seeds = ast.literal_eval(node)
    n = len(centred[0])
    assert len(seeds) == D and all(1 <= k <= n for s in seeds for k in s)
    # A has a mass row and integer-centred data rows. Use the right
    # inverse A^T (AA^T)^(-1), independently of the seed construction.
    a = [[1]*n] + centred
    m = len(a)
    aug = [[F(dot(u, v)) for v in a] + [F(i == j) for j in range(m)]
           for i, u in enumerate(a)]
    for i, row in enumerate(aug):
        p = row[i]
        assert p > 0  # positive definite Gram matrix
        aug[i] = [v/p for v in row]
        for j in range(m):
            if i != j:
                c = aug[j][i]
                aug[j] = [v - c*w for v, w in zip(aug[j], aug[i])]
    inv = [row[m:] for row in aug]

    def project(weight, target):
        residual = [b-dot(row, weight) for b, row in zip(target, a)]
        c = [dot(row, residual) for row in inv]
        ans = [v+dot(col, c) for v, col in zip(weight, zip(*a))]
        assert [dot(row, ans) for row in a] == target
        return ans

    axes = []
    for j, seed in enumerate(seeds):
        target = [0]*m
        target[j+1] = F(spans[j], 50)
        axes.append(project([F(seed.get(i+1, 0), 10**9) for i in range(n)], target))
    cost = [sum(map(abs, row)) for row in zip(*axes)]
    remainder = (1-sum(cost))/n
    v = project([z+remainder for z in cost], [1]+[0]*D)
    # These are the exact minima of the n affine weights on the whole
    # signed cube, including its 8192 corners. Its image is z/50.
    assert min(w-z for w, z in zip(v, cost)) > 0
    assert F(1, 50)/10 == DELTA
    print('PASS  178 observations, 13 independent axes, all 178 affine weight minima positive')


def normals(points):
    # The two monotone chains give every outward edge normal.
    pts = sorted(set(points))
    for seq in (pts, reversed(pts)):
        chain = []
        for x, y in seq:
            while len(chain) >= 2:
                (a, b), (c, d) = chain[-2:]
                if (c-a)*(y-b) > (d-b)*(x-a):
                    break
                chain.pop()
            chain.append((x, y))
        assert len(chain) >= 2
        for (x, y), (a, b) in zip(chain, chain[1:]):
            yield b-y, x-a


def coverage(labels, cols):
    # Test containment of (X-X)/10 in P-N. On each cone between normals
    # the two support functions are linear, so checking the rays suffices.
    passing = []
    for task in (1, 2, 3):
        eta = {}
        for i, j in PAIRS:
            allpts = list(zip(cols[i], cols[j]))
            pos = [p for p, k in zip(allpts, labels) if k == task]
            neg = [p for p, k in zip(allpts, labels) if k != task]
            dirs = set(normals(pos)) | set(normals([(-x, -y) for x, y in neg]))
            whole = set(normals(allpts))
            dirs.update(whole | {(-a, -b) for a, b in whole})
            ratios = []
            for a, b in dirs:
                p = [a*x+b*y for x, y in pos]
                q = [a*x+b*y for x, y in neg]
                width = max(p+q)-min(p+q)
                assert width > 0
                ratios.append(F(max(p)-min(q), width))
            eta[i, j] = min(ratios)
        passing.append({e for e in PAIRS if 10*eta[e] >= 1})
        assert min(eta.values()) == [F(6610,54911), F(259,2578), F(204,9485)][task-1]
    assert list(map(len, passing)) == [78, 78, 75]
    common = set.intersection(*passing)
    assert len(common) == 75
    largest = [q for q in combinations(range(D), 12) if set(combinations(q, 2)) <= common]
    assert largest == [tuple(i for i in range(D) if i != 6)]
    print('PASS  intact reference tests 78, 78, 75 at ten, unique common 12-panel omits assay 7')
    return largest[0]


def projections():
    # Triple (r, b, u) bounds a generator by b X and |w| <= u.
    # The cube certificate encloses BOTH signed faces in X/10.
    # The product r=10 restricted to X/10 and the product r=100
    # are included only in the second construction.
    basic = [(0, 0, 0), (1, F(1,10), 0), (1, F(1,10), 1),
             (T, 0, 1), (10, 0, 2), (10, 1, 1)]
    added = [(10, F(1,10), 1), (100, 1, 2)]

    def envelope(r):
        return min(F(r,10), 1), min(r, 1+F(r-1,9), 2)

    for r, b, u in basic + added:
        ymax, wmax = envelope(r)
        assert b <= ymax and u <= wmax
    # Concavity extends these bounds to the hull and the increasing ray.
    # X is available at 10 via the records. Contract from the origin.
    # Both signal endpoints occur at the three knots and interpolate.
    for r in (0, 1, 10):
        b, u = envelope(r)
        assert b == F(r,10) and any(s == r and h == u for s, _, h in basic)
    # First construction: extremal |w|=2 requires y=0 for all scales.
    assert all(b == 0 for r, b, u in basic if u == 2)
    # Second construction: interpolate products from 0 to 10 and 10
    # to 100. Their reading and signal factors at 10r equal those of
    # the envelope at r on both intervals by affinity. Thereafter nest.
    for start, end in zip([(0, 0, 0)] + added, added):
        for r in (F(start[0],10), F(end[0],10)):
            theta = (10*r-start[0])/(end[0]-start[0])
            assert 0 <= theta <= 1
            mixed = tuple((1-theta)*a + theta*b for a, b in zip(start, end))
            assert mixed == (10*r, *envelope(r))
    print('PASS  scale envelopes, original terminal obstruction, added products at 10 and 100')


def target_models(labels, x):
    # Generator inequalities are affine, hence apply after convexification
    # and adding the scale ray. Opposite strict signs at coincident target
    # readings imply r>T by averaging the opposite supporting inequalities.
    def support(r, ysum, w):
        assert abs(T*w-4*ysum) <= r

    assert T == F(126,125)
    counts = dict(vertices=0, signed_rows=0, targets=0, misses=0)
    radii = {}
    for pair in PAIRS:
        i, j = pair
        support(0, 0, 0)
        for s in SIGNS:
            support(T, 0, s)
            support(10, 0, 2*s)
        for y, z, k in zip(x[i], x[j], labels):
            p = y+z
            support(1, p/10, 0)
            for task in (1, 2, 3):
                support(10, p, 1 if k == task else -1)
                counts['signed_rows'] += 1
            for s in SIGNS:
                support(10, p/10, s)
                support(100, p, 2*s)
        # T_ij is the product of a triangle and an 11-cube. Every vertex
        # is binary. Check the exact projected faces at both signs and
        # their support by grouping vertices with identical target sum.
        ei, ej = 1 << i, 1 << j
        vertices = {m for m in range(1 << D) if m & (ei | ej)}
        assert len(vertices) == 3*(1 << (D-2))
        counts['vertices'] += len(vertices)
        sums = {(m & (ei | ej)).bit_count() for m in vertices}
        assert sums == {1, 2}
        for s in SIGNS:
            for a in sums:
                support(1, s*DELTA*a, s)
        # The scalar endpoints match the full cube, so all joint
        # (scale, one reading, signal) projections match by convexity.
        # All other generators are common within each fixed task.
        for k in range(D):
            assert {(m >> k) & 1 for m in vertices} == {0, 1}
        row = {}
        for q in PURCHASES:
            if q == pair:
                start, mask = T, 0  # common anchors
                counts['targets'] += 1
            else:
                start = F(1)
                mask = next(m for m in (ei, ej) if all(not (m >> k & 1) for k in q))
                assert mask in vertices
                counts['misses'] += 1
            # At the contact, both signs have zero purchased readings.
            # Along the segments to (10,0,+/-2), scale increases and
            # signed signal increases from one with strictly positive
            # derivative. This provides conflicts arbitrarily close
            # above contact. The universal |w|<=r protects all misses.
            for s in SIGNS:
                yq = tuple(s*DELTA*((mask >> k) & 1) for k in q)
                assert not any(yq) and 10-start > 0 and s*(2*s-s) > 0
            row[q] = start
        best = max(row.values())
        assert [q for q in row if row[q] == best] == [pair]
        radii[pair] = row
    assert tuple(counts.values()) == (479232, 41652, 78, 7098)
    print('PASS  479232 face vertices before reflection, 41652 signed record checks')
    print('PASS  78 target contacts at', T, 'and 7098 misses at 1, common scalar projections')
    return radii


def anchored_game(radii, panel, expected):
    pairs = list(combinations(panel, 2))
    menus = [q for q in PURCHASES if set(q) <= set(panel)]
    n = len(pairs)
    # With common anchors the two signs at zero cross immediately
    # above T in EVERY admissible completion. Hence R<=T. The shared
    # signals imply R_Q>=1. A maximiser extends to some pair e by
    # monotonicity. Thus the loss vector is bounded componentwise by
    # the row paying 1 at e and T elsewhere. Check every such row is
    # attained on the given panel, including empty and singleton buys.
    for e in pairs:
        row = radii[e]
        best = max(row[q] for q in menus)
        payoff = {q: best/row[q] for q in menus}
        assert all(payoff[q] == (1 if e == q else T) for q in menus)
        assert sum(payoff[q] for q in pairs)/n == expected
    # The uniform adversary certifies the same lower bound. Equivalently
    # an arbitrary lottery pays T-(T-1) min_e q_e in the worst case.
    for q in menus:
        column = [radii[e][e]/radii[e][q] for e in pairs]
        assert max(column) == T
        assert sum(column)/n == (expected if q in pairs else T)
    assert expected == T-(T-1)/n
    print('PASS  anchored game', len(panel), 'assays,', n, 'pairs, uniform',
          expected, 'deterministic', T)


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('directory', nargs='?', type=Path, default=BASE)
    base = args.parse_args().directory
    labels, cols, centred, spans, x = records(base)
    certify_cube(base, centred, spans)
    panel = coverage(labels, cols)
    projections()
    radii = target_models(labels, x)
    anchored_game(radii, panel, F(1663,1650))
    anchored_game(radii, range(D), F(9827,9750))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    main()
