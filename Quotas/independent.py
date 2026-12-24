"""Independent finite linear programmes for fixed quotas and total variation.

Run python3 -B independent.py PATH_TO_GEOMETRY_LP_JSON using NumPy and SciPy.
Each row is computed from its actual best radius and all sixteen purchase radii.
The LPs receive neither the analytic allocation nor any coordinate floors.
Rational predictions below are used only to compare with the resulting optima
and to choose test inputs. No code from the original solver is imported.

The numerical check covers selected parameter pairs and all non-empty sublists
of the nine explicit rows there. The lower bound for lists of arbitrary
compatible graphs and the extension to continuously varying parameters require
the proofs. Total variation means half the l1 distance on the sixteen purchases.
"""
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog


TOL = 1e-9
HALF = F(1, 2)
ZERO = F(0)
ONE = F(1)
STEP = F(1, 10000)


def check(test, *context):
    if not test:
        raise ArithmeticError(context)


def close(x, y, *context):
    check(np.max(np.abs(np.asarray(x) - np.asarray(y, dtype=float))) <= TOL,
          *context, x, y)


def subsets(items):
    for k in range(1, len(items) + 1):
        yield from combinations(items, k)


def solve(c, A, b, E, d):
    """Primal feasibility and a dual witness under the sole bounds x >= 0."""
    res = linprog(c, A_ub=A, b_ub=b, A_eq=E, b_eq=d, bounds=(0, None),
                  method='highs-ds', options={'primal_feasibility_tolerance': 1e-10,
                                             'dual_feasibility_tolerance': 1e-10})
    check(res.success, res.message)
    x = res.x
    y, z = res.ineqlin.marginals, res.eqlin.marginals
    check(x.min() >= -TOL and np.max(A @ x - b) <= TOL, 'primal feasibility')
    close(E @ x, d, 'equalities')
    check(y.max() <= TOL and np.max(A.T @ y + E.T @ z - c) <= TOL, 'dual feasibility')
    close(c @ x, b @ y + d @ z, 'duality gap')
    return x


def game(data, a):
    purchases = data['purchases']
    expected = {'-', *'12345', *(''.join(p) for p in combinations('12345', 2))}
    check(len(purchases) == 16 and set(purchases) == expected, 'purchases')
    raw = data['radii_by_dilation'][str(a)]
    check(len(raw) == 9, 'row count')
    losses = []
    for row in raw.values():
        radii = [F(v) for v in row]
        check(len(radii) == 16 and min(radii) > 0, 'radii')
        best = max(radii)
        losses.append([(best / r - 1) / (a - 1) for r in radii])
    return np.asarray(losses, dtype=float), purchases


def prediction(a, m):
    lam = (a + 1) / (2 * a + 3)
    W = max(F(5, 12), (2 + m) / 6, (a + 1) * (5 + m) / (3 * (4 * a + 5)))
    b = max(HALF, 2 * a / (2 * a + 3))
    return W, lam, (1 if m == 1 else 3 if m >= b else 6)


def fixed(A, purchases, m):
    E = np.vstack((np.ones(A.shape[1]), np.array(purchases) == '12'))
    return E, np.array([1., float(m)])


def lists(A, purchases, a, m):
    """Minimise worst loss on the full simplex slice for every retained list."""
    E, d = fixed(A, purchases, m)
    B = np.column_stack((A, -np.ones(len(A))))
    E = np.column_stack((E, np.zeros(len(d))))
    c = np.eye(17)[-1]
    W, _, target = prediction(a, m)
    results = []
    for rows in subsets(range(len(A))):
        x = solve(c, B[list(rows)], np.zeros(len(rows)), E, d)
        results.append((len(rows), x[-1]))
    close(results[-1][1], W, 'full game', a, m)
    check(all(value <= float(W) + TOL for _, value in results), 'sublist order', a, m)
    minimisers = [k for k, value in results if abs(value - float(W)) <= TOL]
    check(min(minimisers) == target, 'list size', a, m, min(minimisers), target)
    # The smaller lists must miss the value by much more than round-off.
    check(all(value < float(W) - 100 * TOL for k, value in results if k < target),
          'weak separation', a, m)
    return len(results), min(minimisers)


def ceilings(a, m, W, lam):
    values = {W, W + STEP, HALF, HALF + STEP, W + F(1, 8), (HALF + W) / 2}
    # Candidate switches and their neighbours, even if a switch is inactive.
    for h in (lam, HALF - m / 6, m * (a + 1) / 3):
        if W <= h <= HALF:
            values.update([max(W, h - STEP), h, h + STEP])
    if W <= F(21, 50): values.add(F(21, 50))
    return sorted(values)


def variation(A, purchases, a, m):
    E, d = fixed(A, purchases, m)
    W, lam, _ = prediction(a, m)
    # Find the reference policy independently from the epigraph programme.
    c = np.eye(17)[-1]
    x = solve(c, np.column_stack((A, -np.ones(len(A)))), np.zeros(len(A)),
              np.column_stack((E, np.zeros(2))), d)
    close(x[-1], W, 'reference value', a, m)
    q = x[:-1]
    # TV(p,q) = max_S sum_{i in S}(q_i - p_i). Zero coordinates of q
    # cannot contribute positively. Coordinate 12 is constant on this slice.
    # Check that every numerical zero removed is an exact theoretical zero.
    analytic = np.array([float(m if n == '12' else
                         2 * W - (2 + m) / 3 if n in ('13', '14', '15') else
                         1 - 2 * W if n in ('23', '24', '25') else ZERO)
                         for n in purchases])
    close(q, analytic, 'reference policy', a, m)
    support = [i for i, v in enumerate(analytic) if v > 0 and purchases[i] != '12']
    count = 0
    levels = ceilings(a, m, W, lam)
    for h in levels:
        predicted = min(1 - m, 6 * h - 2 - m, 12 * h - 5, (6 + 3 / lam) * h - 5 - m)
        attained = 0.
        b = np.full(len(A), float(h))
        for indices in subsets(support):
            c = np.zeros(16)
            c[list(indices)] = 1.
            p = solve(c, A, b, E, d)
            deficit = c @ (q - p)
            tv = np.abs(q - p).sum() / 2
            check(deficit <= tv + TOL and tv <= float(predicted) + TOL,
                  'distance witness', a, m, h)
            attained = max(attained, deficit)
            count += 1
        # The empty deficit is zero. At m=1 there is just one possible policy.
        close(attained, predicted, 'TV maximum', a, m, h)
        if a == 3 and m == F(1, 3) and h == W + STEP:
            close(attained, F(51, 40000), 'interior example')
    return len(levels), count


def lower_quota(data):
    """A minimum probability allows a second optimum on the flat segment."""
    a, m = F(3), F(1, 4)
    A, purchases = game(data, a)
    E, d = fixed(A, purchases, m)
    b = np.full(len(A), float(F(5, 12)))
    q = solve(np.zeros(16), A, b, E, d)
    p = solve(-E[1], np.vstack((A, -E[1])), np.append(b, -d[1]), E[:1], d[:1])
    close(E[1] @ p, F(5, 16), 'lower quota')
    close(np.abs(p - q).sum() / 2, F(1, 16), 'lower-quota displacement')
    close(max(A @ p), F(5, 12), 'zero excess')


def main(path):
    data = json.loads(path.read_text(encoding='utf-8'))
    tested = {
        F(101, 100): [ZERO],
        F(149, 100): [HALF - STEP],
        F(3, 2): [HALF - STEP, HALF, HALF + STEP],
        F(151, 100): [F(125, 251), HALF, F(151, 301)],
        F(3): [F(5, 16), F(47, 150), F(1, 3), F(2, 3) - STEP,
               F(2, 3), F(2, 3) + STEP, ONE - STEP, ONE],
        F(100): [F(5, 404), F(200, 203)],
    }
    sizes = {6: 0, 3: 0, 1: 0}
    rows = levels = deficits = 0
    for a, quotas in tested.items():
        A, purchases = game(data, a)
        for m in quotas:
            n, size = lists(A, purchases, a, m)
            rows += n
            sizes[size] += 1
            L, N = variation(A, purchases, a, m)
            levels += L
            deficits += N
            print(f'PASS  a={a}  m={m}  minimum={size}  lists={n}  ceilings={L}  deficit LPs={N}',
                  flush=True)
    lower_quota(data)
    cases = sum(sizes.values())
    print('PASS  fixed-quota cases', cases, 'by minimum list size', sizes)
    print('PASS  sublist LPs', rows, 'reference LPs', cases, 'TV ceilings', levels,
          'deficit LPs', deficits)
    print('PASS  a=3, m=1/3, excess 1/10000 in normalised loss, maximum TV 51/40000')
    print('PASS  2 lower-quota diagnostic LPs, a=3, m=1/4, TV 1/16 at zero excess')
    print('PASS  total LPs', rows + cases + deficits + 2, 'absolute tolerance', TOL)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python3 -B independent.py PATH_TO_GEOMETRY_LP_JSON')
    main(Path(sys.argv[1]))
