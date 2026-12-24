"""Check (D1) to (D7) for the finite games in Online Resource 1.

Requires Python 3.11+, NumPy and SciPy. Rational witnesses use the derived
floors. The LPs receive only the payoffs obtained from the witness radii,
probability constraints and any prescribed quotas. The separate script
deformation_geometry.py checks the geometry at selected parameter values.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog


TOL = 1e-8
ZERO, ONE, HALF = F(0), F(1), F(1, 2)


def require(ok, *message):
    if not ok:
        raise ArithmeticError(message)


def model(h, g, b, a, L):
    """Use every purchase, including the empty set and singletons."""
    r, n = h+g, h+g+b
    I, K, B = range(h), range(h, r), range(r, n)
    purchases = [q for k in range(3) for q in combinations(range(n), k)]
    s = L/(L+2)
    kappa = (a+1)/(L+a+1)
    lam = L/(2*(L+1))
    row_data = []
    for i, j in product(range(r), B):
        for u in ([ONE, s] if i in I else [s]):
            radii = dict.fromkeys(purchases, ONE)
            radii[i, j] = 1+(a-1)*u/(u+(ONE if i in I else s))
            if u == 1:
                for k in K:
                    radii[i, k] = 1+(a-1)*(1-s)/2
            R = max(radii.values())
            losses = [(R/radii[q]-1)/(a-1) for q in purchases]
            # Check every pure column against the proposed linear forms (D1).
            for q, loss in zip(purchases, losses):
                expected = ZERO if q == (i, j) else HALF
                if i in I and u == s:
                    expected = lam*(q != (i, j))
                if u == 1 and len(q) == 2 and q[0] == i and q[1] in K:
                    expected = (1-kappa)/2
                require(loss == expected, 'payoff', i, j, u, q)
            row_data.append(losses)
    return (purchases, np.array(row_data, dtype=float),
            np.array([[int(len(q) == 2 and q[0] == i and q[1] in K)
                       for q in purchases] for i in I], dtype=float))


def aggregate(h, g, b, L, alpha, m):
    r = h+g
    return max((r*b-1+alpha*m)/(2*r*b), (g*b-1+m)/(2*g*b),
               (r*b-1+m)/(2*b*(r+h/L)))


def prescribed(h, g, b, L, alpha, kappa, masses):
    r, m = h+g, sum(masses)
    ordered = sorted(masses, reverse=True)
    values = []
    for l in range(h+1):
        extra = alpha*m + b*kappa*sum(ordered[:l])
        values.extend(((b*(r-l)-1+extra)/(2*b*(r-l)),
                       (r*b-1+extra)/(2*b*(r+l/L))))
    return max(values)


def witness(h, g, b, L, kappa, masses, W):
    """Check a rational optimum, splitting the internal masses equally."""
    r, p, lam = h+g, 1-2*W, L/(2*(L+1))
    weak_floor = p
    strong = [max(ZERO, p-kappa*m, 1-W/lam) for m in masses]
    q = {(i, j): p if i >= h else strong[i]
         for i, j in product(range(r), range(r, r+b))}
    q.update({(i, k): masses[i]/g for i, k in product(range(h), range(h, r))})
    require(sum(q.values()) == 1 and min(q.values()) >= 0, 'probabilities')
    require(all(sum(q[i, k] for k in range(h, r)) == masses[i] for i in range(h)),
            'internal masses')
    actual = max((1-weak_floor)/2,
                 max((1-strong[i]-kappa*masses[i])/2 for i in range(h)),
                 max(lam*(1-x) for x in strong))
    require(actual == W, 'rational row maximum', W, actual)
    return q


def solve(game, quotas, rhs, W):
    """Minimise an epigraph variable with unrestricted lottery support."""
    purchases, losses, _ = game
    n = len(purchases)
    A = np.column_stack((losses, -np.ones(len(losses))))
    E = np.column_stack((np.vstack([np.ones(n), *quotas]), np.zeros(1+len(quotas))))
    d = np.array([1, *rhs], dtype=float)
    c = np.zeros(n+1)
    c[-1] = 1
    result = linprog(c, A, np.zeros(len(A)), E, d, method='highs-ds',
                     options={'dual_feasibility_tolerance': 1e-10,
                              'primal_feasibility_tolerance': 1e-10})
    require(result.success, result.message)
    x, y, z = result.x, result.ineqlin.marginals, result.eqlin.marginals
    err = max(-x.min(), np.max(A@x), np.max(abs(E@x-d)), y.max(),
              np.max(y@A+z@E-c), abs(c@x-z@d), abs(c@x-float(W)))
    require(np.isfinite(err) and err <= TOL, 'value or primal/dual residual', err)
    return dict(zip(purchases, x[:-1]))


def check_case(h, g, b, a, L, counts):
    r, kappa = h+g, (a+1)/(L+a+1)
    alpha = 1-b*kappa
    c = F(r*b-1, 2*r*b)
    tau = min(F(1, r), (r*b-1)/(r*L))
    W = lambda m: aggregate(h, g, b, L, alpha, m)
    require(W(ZERO) == c and W(ONE) == HALF, 'endpoints')
    require((alpha > 0) == (L > (b-1)*(a+1)), 'slope')
    game = model(h, g, b, a, L)
    M = ZERO
    if alpha < 0:
        counts['negative'] += 1
        M = min(h/(h+g*b*kappa), h*(r*b-1)/(r*b*kappa*L-h*alpha))
        require(W(M) < W(M/2) < c and W(M) < W((1+M)/2), 'negative regime')
    elif alpha == 0:
        counts['flat'] += 1
        require(W(h*tau) == c < W((1+h*tau)/2), 'plateau')
        for masses in product((ZERO, tau), repeat=h):
            q = witness(h, g, b, L, kappa, masses, c)
            for i, j in product(range(r), range(r, r+b)):
                require(q[i, j] == F(1, r*b)-(masses[i]/b if i < h else 0), 'D6')
            counts['flat_corners'] += 1
    else:
        counts['positive'] += 1
        require(c < W(HALF) < HALF, 'positive regime')
    witness(h, g, b, L, kappa, [M/h]*h, W(M))
    x = solve(game, [], [], W(M))
    counts['unrestricted'] += 1
    selected = [sum(x[i, k] for k in range(h, r)) for i in range(h)]
    if alpha == 0:
        require(max(selected) <= float(tau)+TOL, 'solver plateau')
    else:
        require(max(abs(z-float(M/h)) for z in selected) <= TOL, 'solver masses')
    for m in sorted({ZERO, F(1, 3), ONE, M}):
        witness(h, g, b, L, kappa, [m/h]*h, W(m))
        solve(game, [game[2].sum(axis=0)], [m], W(m))
        counts['aggregate'] += 1
        masses = [m*(2*i+1)/(h*h) for i in range(h)]
        value = prescribed(h, g, b, L, alpha, kappa, masses)
        require(value >= W(m), 'aggregation')
        q = witness(h, g, b, L, kappa, masses, value)
        x = solve(game, game[2], masses, value)
        counts['vector'] += 1
        # The split among weak coordinates can vary. Cross-pairs are fixed.
        for i, j in product(range(r), range(r, r+b)):
            require(abs(x[i, j]-float(q[i, j])) <= TOL, 'cross-pair', i, j)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    counts = Counter()
    for h, g, b, a in product((1, 2, 4), (1, 2, 3), (2, 3, 5),
                              (F(3, 2), F(3), F(10))):
        for L in (F(2), (b-1)*(a+1), (b-1)*(a+1)+1):
            check_case(h, g, b, a, L, counts)
    print('PASS  rational payoffs, witnesses, slopes and supports', dict(counts))
    total = sum(counts[k] for k in ('unrestricted', 'aggregate', 'vector'))
    print(f'PASS  {total} full-column LPs, value and primal/dual tolerance {TOL:g}')


if __name__ == '__main__':
    main()
