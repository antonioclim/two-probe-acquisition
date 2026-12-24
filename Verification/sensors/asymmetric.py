"""Exact checks for the deformed profile with multiple optimal lotteries. Standard library only."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter
import json


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


def label(I):
    return ''.join((str(i + 1) for i in I)) or '-'
# a=3. Coordinates in fifths. The grid generates the full polytopes.
zero = (0,) * 5
v = (5, 4, 0, 0, 0)
C = {(u, h, *B)
        for u, h in product(range(-10, 11), repeat=2)
        for B in product(range(max(-10, u - 5, h - 4), min(10, u + 5, h + 4) + 1), repeat=3)}
require(zero in C and all((tuple((-t for t in y)) in C for y in C)), 'C')
box = {y for y in C if all((abs(t - w) <= 5 for t, w in zip(y, v)))}
pairs = list(product([0, 1], [2, 3, 4]))
J = [k for n in range(3) for k in combinations(range(5), n)]
rows = {}
inventory = {}
all_counts = Counter()
for i, j, t in [(u, b, v[u]) for u, b in pairs] + [(0, 2, 4)]:
    tag = label((i, j)) + ('*' if t < v[i] else '')
    D = {y for y in box if y[i] - y[j] >= t}
    require(all((tuple((p + u for p in v)) in D for u in range(-5, 6))), 'diagonal')
    require(all(({y[k] for y in D} == set(range(p - 5, p + 6)) for k, p in enumerate(v))), 'intervals')
    require(max((y[i] - y[j] for y in C)) == v[i], 'target width')
    # Oriented inequality r + 2/(t+v_i) (y_i-y_j) >= 1 + 2t/(t+v_i) + 3(w-1).
    # All y, v and t in the test use the same integer scale factor.

    def generators():
        yield (0, 0, zero)
        for y in C:
            for r, w in ((1, 0), (3, 1), (3, -1), (6, 2), (6, -2)):
                yield (r, w, y)
        for y in D:
            yield (1, 1, y)
            yield (1, -1, tuple((-u for u in y)))
    den = t + v[i]
    checks = 0
    for r, w, y in generators():
        require(abs(w) <= min(r, 2) and 5 * abs(w) <= 4 + r, 'amplitude')
        for sign in (-1, 1):
            require((r - 1 - 3 * (sign * w - 1)) * den + 2 * (sign * (y[i] - y[j]) - t) >= 0, 'target')
            if i == 0:
                require((r - 1 - 3 * (sign * w - 1)) * den + 2 * (sign * (y[0] - y[1]) - t + 4) >= 0, 'internal')
            checks += 1
    inventory[tag] = {'D': len(D), 'generators': checks // 2}
    # Search a zero on the purchased projection combining D at r=1 and C at r=3.
    # The dual bounds on the generators give a lower bound and strictness.
    rows[tag] = {}
    for Q in J:
        x = F(t, den) if Q == (i, j) else F(t - 4, den) if Q == (0, 1) and i == 0 else F()
        R = 1 + 2 * x
        if not x:
            ok = any((all((y[k] == 0 for k in Q)) for y in D))
        else:
            m, n = (x.numerator, x.denominator)
            W = {tuple((-m * z[k] for k in Q)) for z in C}
            ok = any((tuple(((n - m) * y[k] for k in Q)) in W for y in D))
        require(ok and R < 6, 'zero witness, then strict interpolation')
        rows[tag][label(Q)] = R
        all_counts[str(R)] += 1
    require(1 + F(2 * (t + v[i]), den) == 3, 'dilation required by the product')
    require(min(rows[tag].values()) == 1, 'product lower bound')
loss = {s: {k: (max(row.values()) / r - 1) / 2 for k, r in row.items()} for s, row in rows.items()}
columns = [label(I) for I in J]
dual = {k: sum((r[k] for s, r in loss.items() if '*' not in s)) / 6 for k in columns}
require(all((dual[k] == (F(5, 12) if k in ['12'] + list(rows)[:-1] else F(1, 2)) for k in columns)), 'dual')


def policy(m):
    q = {k: m if k == '12'
            else F(1, 6) - m / 3 if k in ('13', '14', '15')
            else F(1, 6) if k in ('23', '24', '25')
            else F() for k in columns}
    require(sum(q.values()) == 1 and min(q.values()) >= 0, 'simplex')
    return {s: sum((r[k] * q[k] for k in columns)) for s, r in loss.items()}
tests = {str(z): policy(z) for z in (F(), F(1, 4), F(5, 16), F(1, 3), F(1, 2))}
for m, results in tests.items():
    require(all((y == F(5, 12) for k, y in results.items() if '*' not in k)), 'six contacts')
    require((max(results.values()) == F(5, 12)) == (F(m) <= F(5, 16)), 'seventh model')
# Finite checks of the general scalar argument, distinct from the proof.
grid = 0
for a in [F(11, 10), F(3, 2), F(2), F(3), F(7), F(100)]:
    s = (a + 1) / (a + 2)
    d = 1 - s
    x0 = s / (1 + s)
    cap = min(F(1, 2), F(5, 4) / (a + 1))
    require(d / (1 + d) < F(5, 12) and s / (2 + (a - 1) * d) == F(1, 3), 'constants')
    require((F(5, 6) + cap / 3) * x0 <= F(5, 12), 'corner')
    if cap < F(1, 2):
        require((F(5, 6) + cap / 3) * x0 == F(5, 12), 'sharp corner')
    for x in [F(i, 200) for i in range(101)] + [x0]:
        b = max(F(), x - s * (1 - x))
        f = (x - b) / (1 + (a - 1) * b)
        for k in range(11):
            m = k * cap / 10
            require((F(5, 6) - 2 * m / 3) * x + m * f <= F(5, 12), 'bound')
            grid += 1
print(json.dumps({
    'a': 3,
    'coordinate_unit': '1/5',
    'C': len(C),
    'inventory': inventory,
    'radii': rows,
    'radius_counts': dict(all_counts),
    'all_endpoints_safe': True,
    'normalised_dual': dual,
    'normalised_policy_tests': tests,
    'scalar_tests': grid
}, indent=2, default=str))
