"""Reconstruct the four-probe inequalities by sampling the denominator-cleared gaps,
then invert the tensor Bernstein collocation maps with exact rational arithmetic.
Only the Python standard library is needed."""
from itertools import product
from fractions import Fraction as Q
from math import comb
from functools import lru_cache
import json


def gap(k, U, Y, X, G):
    u = U / 3
    y = 2 * Y / 3
    x = y * X
    g = (G + int(k == '7b')) / 3 if k.startswith('7') else 2 * G / 3
    A = lambda t: 1 + u + t
    p = 2 - 3 * u / 2
    m = 3 - 3 * u / 4
    h = 9 * u / 2
    P = lambda v: p - m * v
    H = lambda t: 1 + u - 1 / A(t)
    K = lambda i, j: 1 + 3 * u / 2 + m * (i + j) / 2
    D = lambda i, j: m * j + P(j) * A(i) * H(j)
    l = Q(3, 4)
    if k == '1':
        return m - A(0) * p - l
    if k == '2':
        return (m / 2 - P(g) * H(g)) * A(g)
    if k == '3':
        return (4 * u + 5 * (x + y) - D(x, y)) * A(y)
    if k == '4':
        return (K(x, y) - D(x, y)) * A(y)
    if k == '5':
        return (Q(1, 2) + 15 * u / 2 + m * (x + y) - D(x, y)) * A(y)
    if k == '6':
        return (K(0, y) - D(0, y) - Q(2, 3) * (P(y) * H(y) - l)) * A(y)
    if k.startswith('7'):
        return (h + (P(g) - 4 * u + l * g) * m / 10 - P(g) * A(0) * H(g)) * A(g)
    if k == '8':
        return (h + m / 2 * (1 / A(0) + 1 / A(g) - 1 - u) - K(0, 0) + l * g) * A(0) * A(g)
    raise ValueError(k)


def B(n, i, t):
    return comb(n, i) * t ** i * (1 - t) ** (n - i)


@lru_cache(None)
def inverse(n):
    M = [[B(n, j, Q(i, max(1, n))) for j in range(n + 1)]
            + [Q(i == j) for j in range(n + 1)]
            for i in range(n + 1)]
    for i in range(n + 1):
        assert M[i][i]
        M[i] = [x / M[i][i] for x in M[i]]
        for j in range(n + 1):
            if j != i:
                M[j] = [x - M[j][i] * y for x, y in zip(M[j], M[i])]
    return [v[n + 1:] for v in M]


def sample(k, degrees):
    at = list(product(*(range(n + 1) for n in degrees)))
    vals = {j: gap(k, *(Q(i, max(n, 1)) for i, n in zip(j, degrees))) for j in at}
    for idx, n in enumerate(degrees):
        if not n:
            continue
        inv = inverse(n)
        vals = {j: sum((f * vals[j[:idx] + (i,) + j[idx + 1:]] for i, f in enumerate(inv[j[idx]]))) for j in at}
    assert min(vals.values()) >= 0
    # Extra tensor grid has enough distinct points along each variable to detect
    # errors even under the coarser proven degrees (5,4,1,3).

    def evaluate(point):
        z = vals
        for n, t in zip(degrees, point):
            z = {j[1:]: sum((B(n, i, t) * z[(i,) + j[1:]] for i in range(n + 1))) for j in z if j[0] == 0}
        return z[()]
    c = 0
    for pt in product(*([Q(2 * i + 1, 2 * v) for i in range(v)] for v in (6, 5, 2, 4))):
        assert evaluate(pt) == gap(k, *pt)
        c += 1
    return {
        'degrees': degrees,
        'count': len(vals),
        'zero': sum((v == 0 for v in vals.values())),
        'smallest_positive': str(min((v for v in vals.values() if v))),
        'other_points': c
    }


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Requires assertions.')
    ks = ('1', '2', '3', '4', '5', '6', '7a', '7b', '8')
    ds = [(2, 0, 0, 0), (3, 0, 0, 2)] + [(4, 3, 1, 0)] * 3 + [(4, 2, 0, 0)] + [(4, 0, 0, 2)] * 3
    a = {k: sample(k, n) for k, n in zip(ks, ds)}
    assert sum((r['count'] for r in a.values())) == 195 and sum((r['zero'] for r in a.values())) == 7
    print(json.dumps(a, indent=2))
