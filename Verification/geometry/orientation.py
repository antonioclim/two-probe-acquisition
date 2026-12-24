"""Check sign assignments, replacement widths and the boundary example.
It does not test support hyperplanes for arbitrary convex sets.
"""
from fractions import Fraction as Q
from itertools import combinations as choose, product
from collections import Counter
import json
if not __debug__:
    raise SystemExit('Do not disable assertions')


def parity_check(n, threshold):
    """An assignment records the product of the two local signs."""
    V = range(n)
    pairs = list(choose(V, 2))
    triples = [tuple((pairs.index(e) for e in choose(tri, 2))) for tri in choose(V, 3)]
    result = {}
    for k in range(threshold, len(pairs) + 1):
        cnt = Counter()
        for E in choose(range(len(pairs)), k):
            cnt['graphs'] += 1
            owned = [t for t in triples if all((i in E for i in t))]
            selected = set((j for t in owned for j in t))
            cuts = [tuple((-s[x] * s[y] for x, y in pairs)) for tail in product((-1, 1), repeat=n - 1) for s in [(1, *tail)]]
            local = {tuple((c[j] for j in sorted(selected))) for c in cuts}
            global_ = {tuple((c[j] for j in E)) for c in cuts}
            for p in product((-1, 1), repeat=k):
                cnt['assignments'] += 1
                signs = dict(zip(E, p))
                if any((signs[i] * signs[j] * signs[h] != -1 for i, j, h in owned)):
                    continue
                cnt['admissible'] += 1
                assert tuple((signs[j] for j in sorted(selected))) in local
                if p not in global_:
                    cnt['no_global_switch'] += 1
                for i, j, h in owned:
                    for l, m, r in [(i, j, h), (j, h, i), (h, i, j)]:
                        assert signs[l] == -signs[m] * signs[r]
                        cnt['forced_parities'] += 1
        result[k] = dict(cnt)
    return result


def width_check():
    """Scaled coordinates are 4*v. Any surviving width must be positive."""
    E = list(choose(range(3), 2))
    cnt = Counter()
    candidates = list(product((-1, 1), repeat=2))
    for v in product(range(-4, 5), repeat=3):
        for choices in product(candidates, repeat=3):
            cnt['cases'] += 1
            widths = [v[i] * a + v[j] * b for (i, j), (a, b) in zip(E, choices)]
            if min(widths) <= 0:
                continue
            cnt['positive'] += 1
            parity = [a * b for a, b in choices]
            if parity[0] * parity[1] * parity[2] != -1:
                cnt['positive_wrong_parity'] += 1
                continue
            cnt['coherent'] += 1
            assert 2 * max(widths) == sum(widths) and widths.count(max(widths)) == 1
            for r, (i, j) in enumerate(E):
                q = -parity[(r + 1) % 3] * parity[(r + 2) % 3]
                allowed = [(a, b) for a, b in candidates if a * b == q and a * v[i] + b * v[j] > 0]
                assert allowed == [choices[r]]
                cnt['unique_replacements'] += 1
    assert cnt['cases'] == 9 ** 3 * 4 ** 3
    return dict(cnt)


def det(M):
    a, b, c = M
    return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])


def poly(rows):
    """Bounded three-dimensional H-polytope. Enumerate all active bases."""
    X = set()
    for B in choose(rows, 3):
        A = [a for a, _ in B]
        den = det(A)
        if not den:
            continue
        x = tuple((Q(det([[b if j == k else a[j] for j in range(3)] for a, b in B]), den) for k in range(3)))
        if all((sum((s * t for s, t in zip(a, x))) <= b for a, b in rows)):
            X.add(x)
    return sorted(X)


def boundary():
    """Exact boundary A=3/2. Each inequality is affine in a, so check intercept and slope."""
    V = range(3)
    E = list(choose(V, 2))
    unit = [tuple((int(k == i) for k in V)) for i in V]

    def side(e, s):
        return tuple((s * int(i in e) for i in V))
    Crows = [(side(e, s), Q(3, 2) if len(e) == 2 else Q(1)) for e in E + [(i,) for i in V] for s in (-1, 1)]
    C = poly(Crows)
    assert len(C) > 0
    alpha = Q(2, 5)
    assert (1 - alpha) / alpha == Q(3, 2)
    checks = 0
    sizes = []
    for i, j in E:
        D = poly(Crows + [(side((q,), -1), Q(0)) for q in V] + [(side((i, j), -1), Q(-1))])
        sizes.append(len(D))
        assert unit[i] in D and unit[j] in D
        assert all((min((y[q] for y in D)) == 0 and max((y[q] for y in D)) == 1 for q in V))
        # Input at scale 1, signal 1, and opposite endpoint at scale a.
        y0 = tuple((Q(1, 2) if q in (i, j) else Q(0) for q in V))
        y1 = tuple((Q(-3, 4) if q in (i, j) else Q(0) for q in V))
        assert all((sum((x * y for x, y in zip(row, y1))) <= b for row, b in Crows))
        assert all((sum((x * y for x, y in zip(row, y0))) <= b for row, b in Crows))
        assert y0[i] + y0[j] == 1 and min(y0) >= 0
        assert all(((1 - alpha) * r + alpha * s == 0 for r, s in zip(y0, y1)))
        assert min((y[i] + y[j] for y in C)) == Q(-3, 2)
        assert all((any((all((pt[k] == 0 for k in e)) for pt in [unit[i], unit[j]])) for e in E if e != (i, j)))
        generators = [(0, 0, (0, 0, 0), 0)]
        generators += [(1, 0, y, 0) for y in C]
        generators += [(1, 0, tuple((s * t for t in y)), s) for y in D for s in (-1, 1)]
        generators += [(0, z, y, z * s) for z in (1, 2) for y in C for s in (-1, 1)]
        for t, k, y, w in generators:
            for s in (-1, 1):

                def slack(a):
                    l = (a - 1) * alpha
                    return t + k * a + l * s * (y[i] + y[j]) - 1 - l - a * (s * w - 1)
                assert slack(2) >= slack(1) >= 0
                checks += 1
    assert not any((all((s[i] * s[j] == -1 for i, j in E)) for s in product((-1, 1), repeat=3)))
    return {
        'vertices_C': len(C),
        'vertices_D': sizes,
        'signed_affine_inequalities': checks,
        'A': '3/2',
        'delta': '1/2',
        'orientation_exists': False
    }


if __name__ == '__main__':
    out = {'graph_4': parity_check(4, 5), 'graph_5': parity_check(5, 7), 'width': width_check(), 'boundary': boundary()}
    assert out['graph_5'][7]['no_global_switch'] > 0
    assert not any((d.get('no_global_switch') for d in out['graph_5'].values() if d['graphs'] != 120))
    print(json.dumps(out, indent=2))
