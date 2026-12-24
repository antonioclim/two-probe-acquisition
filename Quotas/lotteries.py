"""Finite audit of the quota game, with losses derived from geometry_lp.json.

Use Python 3.11+ with its standard library. Run with --lp to add independent
numerical optimisation on the 16 purchase columns (requires SciPy). Run
geometry_lp.py --certificates first to verify the geometric inputs themselves.

The exact lower bounds are constructed as probability mixtures of real rows.
The primal allocation is checked against every row. At each tested optimum
the column floors sum to one, so even asymmetric lotteries cannot improve
the assignment or give a different optimum at the specified exact mass.

All non-empty subsets of the nine explicit rows are tested at discriminating
quotas. These tests complement the analytical necessity argument, which also
covers finite lists containing completions other than the nine explicit ones.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import random

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE/'geometry_lp.json').read_text(encoding='utf-8'))
Q = tuple(DATA['purchases'])
U, V = ('13', '14', '15'), ('23', '24', '25')
B = tuple(k+'*' for k in U)
NAMES = U+V+B
H, W0 = F(1, 2), F(5, 12)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def rows(a, raw):
    """Convert each radius vector to the normalised losses for its own best purchase."""
    require(set(raw) == set(NAMES), 'model labels')
    result = {}
    for name in NAMES:
        radii = list(map(F, raw[name]))
        best = max(radii)
        result[name] = {k: (best/r-1)/(a-1) for k, r in zip(Q, radii, strict=True)}
    return result


def loss(D, q):
    return max(sum(row[i]*p for i, p in q.items() if p) for row in D.values())


def closed(t, q):
    u, v = min(q[k] for k in U), min(q[k] for k in V)
    return max((1-v)/2, (1-u)/2-q['12']/6, t*(1-u))


def thresholds(a):
    a = F(a)
    return min(H, F(5, 4)/(a+1)), 2*a/(2*a+3)


def largest(a, w):
    a, w = F(a), F(w)
    require(a > 1 and w >= W0, 'infeasible ceiling or scale')
    return min(F(1), 6*w-2, 3*(4*a+5)*w/(a+1)-5)


def solve(a, m):
    """Optimal normalised loss and complete distribution at an exact quota."""
    a, m = F(a), F(m)
    require(a > 1 and 0 <= m <= 1, 'domain')
    w = max(W0, (2+m)/6, (a+1)*(5+m)/(3*(4*a+5)))
    q = dict.fromkeys(Q, F(0))
    q['12'] = m
    q.update({k: 2*w-(2+m)/3 for k in U})
    q.update({k: 1-2*w for k in V})
    return w, q


def grid_for(a):
    """Exact grid plus breakpoints, interior tests and two-sided perturbations."""
    l, r = thresholds(a)
    critical = {F(0), F(1), l, r, H, (l+r)/2, l/2, (1+r)/2, F(1, 3)}
    grid = {F(i, 384) for i in range(385)}
    for point in critical:
        for delta in (-1, 0, 1):
            m = point + F(delta, 10**9)
            if 0 <= m <= 1:
                grid.add(m)
    return sorted(grid), critical


def mass(t, m, w, subset):
    """Minimum probability required by the retained row inequalities, including m."""
    t, m, w = F(t), F(m), F(w)
    require(t > 0 and 0 <= m <= 1 and w >= 0, 'invalid mass arguments')
    subset = set(subset)
    require(subset.issubset(NAMES), 'unknown row')
    v = max(F(0), 1-2*w)
    u = max(F(0), 1-2*w-m/3)
    b = max(F(0), 1-w/t)
    return m + len(subset.intersection(V))*v + sum(
        max(u if k in subset else F(0), b if k+'*' in subset else F(0)) for k in U)


def certificates(t, D):
    """Compute each dual column directly, then check an affine minorant in m."""
    planes = []
    # Weights of the uniform groups V, U and B in that order.
    for p, r, b in ((H, H, 0), (1, 0, 0), (2*t/(1+2*t), 0, 1/(1+2*t))):
        weights = dict(zip(V+U+B, [p/F(3)]*3+[r/F(3)]*3+[b/F(3)]*3, strict=True))
        require(min(weights.values()) >= 0 and sum(weights.values()) == 1, 'dual weights')
        costs = {k: sum(D[i][k]*weights[i] for i in NAMES) for k in Q}
        planes.append((min(costs[k] for k in Q if k != '12'), costs['12']))
    require(planes == [(W0, W0), (F(1, 3), H),
                       (5*t/(3*(1+2*t)), 2*t/(1+2*t))], 'dual columns')
    return planes


def subsets(a, t, D):
    """Count surviving subsets for each preservation requirement.

    Strict budget slack at a tested quota means a slightly smaller ceiling
    remains feasible by continuity. If a positive floor binds the budget,
    its slope excludes any smaller ceiling. All tested quotas are below 1.
    """
    l, r = thresholds(a)
    middle = (l+r)/2 if l < r else H
    wm = solve(a, middle)[0]
    endpoint = {'12': H, **dict.fromkeys(U, F(0)), **dict.fromkeys(V, F(1, 6))}
    tally = [0, 0, 0]
    for size in range(1, 10):
        for subset in combinations(NAMES, size):
            ordinary = set(U+V).issubset(subset)
            relaxed = len(set(B).intersection(subset))
            at_zero = mass(t, 0, W0, subset)
            require(at_zero <= 1 and (at_zero == 1) == ordinary, 'ordinary row test')
            if not ordinary:
                continue
            tally[0] += 1
            # One relaxed row is enough to cut the ordinary optimum segment.
            cuts = loss({i: D[i] for i in subset}, endpoint) > W0
            require(cuts == (a > F(3, 2) and relaxed > 0), 'endpoint cut')
            tally[1] += int(cuts or t <= W0)
            used = mass(t, middle, wm, subset)
            require(used <= 1 and (used == 1) == (relaxed == 3 or t <= W0),
                    'interior quota test')
            tally[2] += int(used == 1)
    require(tally == ([8, 7, 1] if a > F(3, 2) else [8, 8, 8]), 'subset counts')
    return tally


def numerical(D, m, w, q, low):
    """Separate LPs for an exact probability and a lower quota, with all columns."""
    from scipy.optimize import linprog
    c = [0]*16+[1]
    G = [[float(row[k]) for k in Q]+[-1] for row in D.values()]
    e = [int(k == '12') for k in Q]+[0]
    for floor in (False, True):
        A, b = [[1]*16+[0]], [1]
        g, h = G.copy(), [0]*9
        if floor:
            g.append([-x for x in e])
            h.append(-float(m))
        else:
            A.append(e)
            b.append(float(m))
        s = linprog(c, A_ub=g, b_ub=h, A_eq=A, b_eq=b, method='highs')
        require(s.success and abs(s.fun-float(w)) < 1e-9, 'LP objective')
        z = s.x[Q.index('12')]
        if not floor or m >= low:
            ref = q
        else:
            require(float(m)-1e-9 <= z <= float(low)+1e-9, 'plateau')
            ref = dict.fromkeys(Q, 0)
            ref.update({'12': z, **dict.fromkeys(U, 1/6-z/3), **dict.fromkeys(V, 1/6)})
        require(max(abs(s.x[i]-float(ref[k])) for i, k in enumerate(Q)) < 1e-8,
                'LP policy')


def example(D):
    order = ('12',)+U+V
    def tickets(nums, den):
        q = dict.fromkeys(Q, F(0))
        q.update(zip(order, (F(n, den) for n in nums), strict=True))
        require(sum(q.values()) == 1 and min(q.values()) >= 0, 'ticket distribution')
        return q

    def marginals(q):
        return [sum(q[k] for k in Q if i in k) for i in '12345']

    m = F(1, 3)
    w, q = solve(3, m)
    line = tickets((6, 1, 1, 1, 3, 3, 3), 18)
    require(q == tickets((51, 9, 9, 9, 25, 25, 25), 153), 'exact quota probabilities')
    require(loss(D, line) == F(34, 81) and w == loss(D, q) == F(64, 153), 'exact quota')
    require(1+2*w-F(11, 6) == F(1, 306) and 2*(loss(D, line)-w) == F(4, 1377),
            'ratio penalties')
    bad = tickets((147, 27, 24, 24, 73, 73, 73), 441)
    seven = {k: D[k] for k in NAMES[:7]}
    require(mass(F(4, 9), m, F(184, 441), seven) == 1, 'seven-row lower bound')
    require(loss(seven, bad) == F(184, 441) < w < loss(D, bad) == F(556, 1323),
            'seven-row counterexample')
    for k in B[1:]:
        require(loss({k: D[k]}, bad) == F(556, 1323), 'omitted permutation')
    cap = F(21, 50)
    full = tickets((71, 11, 11, 11, 32, 32, 32), 200)
    fixed = tickets((201, 33, 33, 33, 100, 100, 100), 600)
    require(largest(3, cap) == full['12'] == F(71, 200), 'inverse ceiling')
    require(solve(3, full['12']) == (cap, full), 'inverse policy')
    require(fixed['12'] == 3*(cap/F(4, 9)-F(5, 6)) == F(67, 200), 'fixed line')
    require(loss(D, full) == loss(D, fixed) == cap and 1+2*cap == F(46, 25), 'ratio')
    require(marginals(full) == [F(x, 200) for x in (104, 167, 43, 43, 43)], 'marginal 200')
    require(marginals(fixed) == [F(x, 600) for x in (300, 501, 133, 133, 133)], 'marginal 600')
    print('PASS  fixed line, exact quota, seven-row counterexample, ratio ceiling and marginals')


def main(lp):
    require(set(Q) == {''.join(p) or '-' for k in range(3)
                       for p in combinations('12345', k)} and len(Q) == 16, 'purchases')
    rng = random.Random(23122026)
    samples = lots = problems = groups = 0
    for key, raw in DATA['radii_by_dilation'].items():
        a = F(key)
        t = (a+1)/(2*a+3)
        D = rows(a, raw)
        planes = certificates(t, D)
        for k in Q:
            for j in Q:
                q = {h: F(2*int(h == k)+int(h == j), 3) for h in Q}
                require(closed(t, q) == loss(D, q), 'two-point lottery')
                lots += 1
        for _ in range(256):
            c = [rng.randrange(100) if rng.random() < 0.65 else 0 for k in Q]
            c[rng.randrange(16)] += 1
            q = {k: F(n, sum(c)) for k, n in zip(Q, c, strict=True)}
            require(closed(t, q) == loss(D, q), 'asymmetric lottery')
            lots += 1
        count = subsets(a, t, D)
        groups += 511
        l, r = thresholds(a)
        grid, critical = grid_for(a)
        last = F(0)
        for m in grid:
            w, q = solve(a, m)
            require(sum(q.values()) == 1 and min(q.values()) >= 0, 'primal feasibility')
            require(w == max((1-m)*c+m*d for c, d in planes) == loss(D, q) == closed(t, q),
                    'primal-dual value')
            require(mass(t, m, w, NAMES) == 1, 'binding probability budget')
            require(w >= last and (w == W0) == (m <= l), 'monotonicity and flat interval')
            require(largest(a, w) == max(m, l), 'inverse probability')
            if a > F(3, 2):
                predicted = W0 if m <= l else t*(5+m)/(3*(1+2*t)) if m <= r else (2+m)/6
            else:
                predicted = max(W0, (2+m)/6)
            require(w == predicted, 'branch')
            last = w
            samples += 1
            if lp and (m in critical or (m*48).denominator == 1):
                numerical(D, m, w, q, l)
                problems += 2
        if a == 3:
            example(D)
        print('a =', key, '| quotas', len(grid), '| surviving subsets by requirement', count)
    require((samples, lots, groups) == (5238, 6656, 6643), 'audit coverage')
    print('PASS ', samples, 'exact quota checks,', lots, 'test lotteries,', groups,
          'nonempty subset checks')
    if lp:
        require(problems == 1362, 'LP coverage')
        print('PASS ', problems, 'numerical LPs for equality and floor, value tolerance 1e-9')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--lp', action='store_true', help='also solve the numerical LPs')
    main(parser.parse_args().lp)
