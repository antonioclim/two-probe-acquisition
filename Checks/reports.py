"""Finite rational checks for disjoint and ambiguous calibration reports.

Test the rank constructions, supporting inequality, strict matches, finite
target games and the heterogeneous-base bound. No optimisation library is
required. Checks on specific instances complement the analytic proofs.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product


def check(ok, *data):
    if not ok:
        raise ArithmeticError(data)


def paths(n):
    vertices = range(n)
    out = []
    for t in range((n + 1) // 2):
        order = [(t + ((k + 1) // 2) * (-1 if k % 2 else 1)) % n
                 for k in vertices]
        check(sorted(order) == list(vertices), 'permutation')
        out.append(tuple(order.index(i) for i in vertices))
    return out


def in_face(c, pair, y):
    i, j = pair
    n = len(c)
    return (y[j] - y[i] == c[j] - c[i] and
            all(abs(v) <= 2*n and abs(v-r) <= n for r, v in zip(c, y)) and
            all(abs(y[h]-y[k]) <= abs(c[h]-c[k])
                for h, k in combinations(range(n), 2)))


def visible(n, rows, purchases, stats):
    for pair in rows:
        i, j = pair
        possible = set()
        for c in paths(n):
            for u in (-n, n):
                check(in_face(c, pair, [r+u for r in c]), 'scalar endpoints')
                stats['face_endpoints'] += 1
            if abs(c[i] - c[j]) == 1:
                for u,v in ((i,j), (j,i)):
                    y = [0]*n
                    y[u] = c[u] - c[v]
                    check(in_face(c, pair, y), 'signed unit vector')
                    possible.update(Q for Q in purchases if all(y[t] == 0 for t in Q))
        check(possible == set(purchases)-{pair}, 'missed purchases')
        stats['visible_misses'] += len(possible)


def support(a, stats):
    M, ell = (a+1)/2, (a-1)/2
    # r, normalised target difference, signal. Endpoints of the intervals
    # on the generators suffice since the supporting inequality is affine.
    rows = [(0, 0, 0), (1, 1, 1), (1, -1, -1), (1, 1, 0), (1, -1, 0)]
    for r, w in ((a, 1), (2*a, 2)):
        rows.extend((r, x, z) for x, z in product((-1, 1), (-w, w)))
    for r, x, w in rows:
        for sign in (-1, 1):
            check(r+ell*sign*x >= M+a*(sign*w-1), 'support')
            stats['support'] += 1


def merged(n, a, rows, purchases, stats):
    rho = (a+1)/(2*a)
    B = 1+4*(a-1)
    for pair in rows:
        for Q in purchases:
            r = rho if Q != pair else rho*a
            # A common report permits a matching negative reading with
            # z>1. Try two excesses in the original (unscaled) coordinates.
            y = [F(1) if i in Q else -B for i in range(n)]
            for delta in (F(1, 20), F(1, 100000)):
                z = 1+delta/a
                t = (r+rho*delta)/rho
                check(1<z<=min(t,2), 'signal')
                for i,j in rows:
                    val = t - ((a-1)*z if (i,j)==pair else 0)
                    check((y[i]+y[j])/2 <= val, 'merged match')
                stats['merged_matches'] += 1


def games(a, rows, purchases, stats):
    # Uniform target law versus arbitrary purchases, and uniform pair
    # purchase law versus arbitrary target. The two values must agree.
    M = (a+1)/2
    N = len(rows)
    for base in (F(1), M/a):
        radii = [[M if Q == e else base for Q in purchases] for e in rows]
        ratios = [[max(row)/r for r in row] for row in radii]
        upper = max(sum(row[:N])/N for row in ratios)
        lower = min(sum(col)/N for col in zip(*ratios))
        check(upper == lower == M/base-(M/base-1)/N, 'game')
        stats['games'] += 1


def heterogeneous(a, stats):
    # Enumerate non-decreasing vectors of N product radii, including
    # zero bases. Solve the scalar normalisation by a prefix scan.
    for N in (6, 10, 15):
        for p in combinations_with_replacement((F(0), F(1,3), F(1), F(7,3)), N):
            if not p[-1]:
                continue
            C = a*p[-1]
            den = F(0)
            for k, x in enumerate(reversed(p), 1):
                if not x or (k > 1 and a*x <= C):
                    break
                den += 1/x
                C = (a*(k-1)+1)/den
            z = [max(F(0), (a-C/x)/(a-1)) if x else F(0) for x in p]
            check(sum(z) == 1, 'normalisation')
            D = sum(x*y for x,y in zip(p,z))
            bound = a-(a-1)/N
            check(C/D <= bound and (C/D == bound) == (p[0] == p[-1]), 'equality')
            check(all(x*(a-(a-1)*y) <= C for x,y in zip(p,z)), 'row bound')
            stats['base_vectors'] += 1


def main():
    stats = Counter()
    factors = tuple(map(F, ('101/100', '3/2', '3', '29/4')))
    for a in factors:
        support(a, stats)
        heterogeneous(a, stats)
    for n in range(4, 65):
        rows = list(combinations(range(n), 2))
        ranks = paths(n)
        check(all(any(abs(c[i]-c[j]) == 1 for c in ranks) for i,j in rows), 'cover')
        stats['orders'] += 1
        if n <= 8:
            purchases = rows + [(i,) for i in range(n)] + [()]
            visible(n, rows, purchases, stats)
            for a in factors:
                merged(n, a, rows, purchases, stats)
                games(a, rows, purchases, stats)
    print('PASS  report checks', dict(stats))


if __name__ == '__main__':
    main()
