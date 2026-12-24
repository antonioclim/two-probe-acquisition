"""Independent two-state LP checks of the witness graphs in Online Resource 1.

Requires Python 3.11+, NumPy and SciPy. The LPs use only the generator sets
in D2. The analytic radius is used for comparison after the two solves.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations

import numpy as np
from scipy.optimize import linprog


TOL = 1e-8
CASES = [(1, 1, 3, F(3), F(4, 5)), (2, 2, 2, F(3), F(1, 2)),
         (2, 2, 3, F(3), F(4, 5)), (3, 2, 3, F(3), F(9, 10))]


def graph(h, g, b, a, s, e, j, u):
    """Two independent states. In each, unused weight goes to the origin.

    Each block contains a weight and its weighted reading vector. Signs of
    the two product signals can be chosen at their respective favourable
    limits because readings do not depend on them and only the lower bounds
    on the two signed signals matter. Neither reflection nor a common set
    of weights is imposed. The final variable is reserved for the objective.
    """
    r, n = h+g, h+g+b
    v = [1.0]*h + [float(s)]*g + [0.0]*b
    size = 10*(n+1)+1
    basis = np.eye(size)
    G, rhs, scale, signal, readings = [], [], [], [], []
    for side, sign in enumerate((1, -1)):
        blocks = basis[side*5*(n+1):(side+1)*5*(n+1)].reshape(5, n+1, size)
        weights = blocks[:, 0]
        G.append(weights.sum(axis=0))
        rhs.append(1)
        scale.append(np.array([1, 1, 1, float(a), 2*float(a)]) @ weights)
        signal.append(np.array([sign, -sign, 0, 1, 2]) @ weights)
        readings.append(blocks[:, 1:].sum(axis=0))
        for kind, block in enumerate(blocks):
            w, y = block[0], block[1:]
            inequalities = [-w]  # non-negative weight
            for z in y:
                inequalities.extend((z-2*w, -z-2*w))
            for i in range(r):
                for l in range(r, n):
                    diff = y[i]-y[l]
                    inequalities.extend((diff-v[i]*w, -diff-v[i]*w))
            if kind < 2:  # D and its reflection
                orientation = 1 if kind == 0 else -1
                for i in range(n):
                    offset = orientation*y[i]-v[i]*w
                    inequalities.extend((offset-w, -offset-w))
                inequalities.append(float(u)*w-orientation*(y[e]-y[j]))
            G.extend(inequalities)
            rhs.extend([0]*len(inequalities))
    return (np.asarray(G), np.asarray(rhs), np.asarray(scale), np.asarray(signal),
            readings[0]-readings[1], basis[-1])


def solve(c, A, rhs, E):
    """All variables are free, including the cost and signed margin."""
    z = np.zeros(len(E))
    result = linprog(c, A_ub=A, b_ub=rhs, A_eq=E, b_eq=z,
                     bounds=(None, None), method='highs-ds',
                     options={'primal_feasibility_tolerance': 1e-10,
                              'dual_feasibility_tolerance': 1e-10})
    if not result.success:
        raise ArithmeticError(result.message)
    x, y, t = result.x, result.ineqlin.marginals, result.eqlin.marginals
    err = max(np.max(A@x-rhs), np.max(abs(E@x), initial=0), np.max(y),
              np.max(abs(y@A+t@E-c)), abs(c@x-y@rhs))
    if not np.isfinite(err) or err > TOL:
        raise ArithmeticError(('primal or dual residual', err))
    return result.fun


def threshold(model, q):
    G, rhs, scale, signal, difference, target = model
    E = difference[list(q), :]
    # Minimise the common scale with both signed signals at least one.
    radius = solve(target, np.vstack((G, scale-target, -signal)),
                   np.concatenate((rhs, [0, 0, -1, -1])), E)
    # Maximise the smaller signed signal at the computed common scale.
    best = -solve(-target, np.vstack((G, scale, target-signal)),
                  np.concatenate((rhs, [radius, radius, 0, 0])), E)
    if abs(best-1) > TOL:
        raise ArithmeticError(('unexpected contact margin', best-1))
    return radius


def check_case(h, g, b, a, s):
    r, n = h+g, h+g+b
    purchases = [q for k in range(3) for q in combinations(range(n), k)]
    count = graphs = 0
    for i in range(r):
        for j in range(r, n):
            for u in ([F(1), s] if i < h else [s]):
                model = graph(h, g, b, a, s, i, j, u)
                for q in purchases:
                    actual = threshold(model, q)
                    gain = F(0)
                    if q == (i, j):
                        gain = u/(u+(1 if i < h else s))
                    elif u == 1 and len(q) == 2 and q[0] == i and h <= q[1] < r:
                        gain = (1-s)/2
                    expected = 1+(a-1)*gain
                    if abs(actual-float(expected)) > TOL:
                        raise ArithmeticError((h, g, b, a, s, i, j, u, q, actual, expected))
                    count += 1
                graphs += 1
    print(f'PASS  n={n} h={h} g={g} b={b} a={a} s={s} graphs={graphs} '
          f'purchases={len(purchases)} thresholds={count}', flush=True)
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    count = sum(check_case(*case) for case in CASES)
    print(f'PASS  {count} witness radii and {count} zero margins, {2*count} LPs')
    # A separate diagnostic outside the theorem. A non-target strong pair
    # sharing its first probe with the target need no longer have radius one.
    s, a = F(2, 5), F(3)
    model = graph(2, 2, 2, a, s, 0, 4, F(1))
    radius = threshold(model, (0, 5))
    lower = 1+(a-1)*(1-2*s)/2
    if radius < float(lower)-TOL:
        raise ArithmeticError(('boundary test', radius, lower))
    print(f'PASS  s={s} outside range, missed pair radius={radius:.10f}, lower bound={lower}')
    print(f'PASS  {2*count+2} numerical LPs including boundary diagnostic, tolerance {TOL:g}')


if __name__ == '__main__':
    main()
