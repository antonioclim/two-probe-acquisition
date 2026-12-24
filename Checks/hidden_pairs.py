"""Two hidden regimes with independent pair radii.

Rational checks use a finite selection of models and scales. With --lp,
solve the relaxed matching programmes on the product and on the true
regimes, then solve the lottery over the single-target models. These tests
complement the analytic argument for all n and transfer factors.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations


def check(ok, *data):
    if not ok:
        raise ArithmeticError(data)


def pairs(n):
    return list(combinations(range(n), 2))


def negative(y, z, t, e, a):
    B = 1 + 4*(a-1)
    return (0 <= z <= min(t, 2) and all(-B <= v <= 1 for v in y)
            and all(y[i]+y[j] <= 2*(t-d*z) for (i, j), d in e.items()))


def test_model(n, a, e, purchases, counts):
    B = 1 + 4*(a-1)
    check(all(0 <= v <= a-1 for v in e.values()))
    for t in (F(0), F(1, 3), F(1), F(3, 2), F(2), F(5)):
        z = min(t, 2)
        for i in range(n):
            for value in (-B, F(1)):
                y = [-B]*n
                y[i] = value
                check(negative(y, z, t, e, a), 'one-coordinate projection')
                counts['single_corners'] += 1
        y = [min(1, t)]*n
        check(negative(y, F(0), t, e, a), 'reading endpoint')
        check(negative(y, z, a*t, e, a), 'product transfer')
        counts['transfer'] += 1
    for Q in purchases:
        y = [1 if i in Q else -B for i in range(n)]
        d = e.get(Q, F(0))
        for gap in (F(1, 5), F(1, 100000)):
            r = 1+d+gap
            z = 1+gap/(1+d)
            check(1 < z <= min(r, 2) and negative(y, z, r, e, a), 'real match', Q)
            check(negative(y, F(0), 1+gap, e, a), 'product reading', Q)
            check(negative([-B]*n, 1+gap, 1+gap, e, a), 'product intensity')
            if d > 0:
                check(not negative(y, z, 1+d, e, a), 'strict endpoint', Q)
            counts['matches'] += 1
    counts['models'] += 1


def solve_model(n, a, e, purchases, counts):
    import numpy as np
    from scipy.optimize import linprog
    B = float(1+4*(a-1))
    # Variables are y[0:n], negative magnitude z, positive magnitude u, scale t.
    for product in (False, True):
        A = np.zeros((len(e)+2, n+3))
        for row, ((i, j), d) in enumerate(e.items()):
            A[row, i] = A[row, j] = .5
            A[row, n] = 0 if product else float(d)
        A[-2, n] = A[-1, n+1] = 1
        A[:, -1] = -1
        for Q in purchases:
            bounds = [(1, 1) if i in Q else (-B, 1) for i in range(n)]
            # Closure of the two strict signs. The rational checks above
            # exhibit actual conflicts arbitrarily near these minima.
            bounds.extend([(1, 2), (1, 2), (0, None)])
            ans = linprog([0]*(n+2)+[1], A_ub=A, b_ub=np.zeros(len(A)),
                          bounds=bounds, method='highs')
            expected = 1 if product else 1+e.get(Q, F(0))
            check(ans.success and abs(ans.fun-float(expected)) < 1e-8, 'LP', Q)
            check(min(ans.slack) >= -1e-8, 'primal feasibility')
            counts['matching_LPs'] += 1


def solve_game(a, targets, purchases, counts):
    from scipy.optimize import linprog
    N = len(targets)
    A = [[1 if c == t else float(a) for c in purchases]+[-1] for t in targets]
    ans = linprog([0]*len(purchases)+[1], A_ub=A, b_ub=[0]*N,
                  A_eq=[[1]*len(purchases)+[0]], b_eq=[1], method='highs')
    check(ans.success and abs(ans.fun-float(a-(a-1)/N)) < 1e-8, 'lottery')
    check(max(abs(x-(1/N if len(c) == 2 else 0))
              for c, x in zip(purchases, ans.x)) < 1e-8, 'uniform optimum')
    counts['game_LPs'] += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lp', action='store_true')
    opt = parser.parse_args()
    counts = Counter()
    for n in (4, 5, 6, 8):
        edges = pairs(n)
        N = len(edges)
        purchases = [()]+[(i,) for i in range(n)]+edges
        for a in (F(101, 100), F(3), F(17, 3)):
            # One extremal row per target, then one non-binary joint table.
            tables = [{e: (a-1 if e == t else F(0)) for e in edges} for t in edges]
            tables.append({e: (a-1)*j/(N-1) for j, e in enumerate(edges)})
            for e in tables:
                test_model(n, a, e, purchases, counts)
                if opt.lp:
                    solve_model(n, a, e, purchases, counts)
            if opt.lp:
                solve_game(a, edges, purchases, counts)
            if n == 5 and a == 3:
                check(a-(a-1)/N == F(14, 5))
    print('PASS  two hidden regimes', dict(counts))


if __name__ == '__main__':
    main()
