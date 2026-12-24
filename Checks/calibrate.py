"""Exact checks for the symmetric profile, with rational arithmetic.

The public generators have levels a and 2a. A is the imposed upper bound
on dilation or None if removed. D is the least dilation of a delayed
witness with the same public projections. This file checks finite
identities and supporting inequalities. The proof for all compatible
graphs needs the convexity and interpolation arguments in the paper.
"""
from fractions import Fraction as F
from itertools import product


def cap(a, A=None):
    """Effective dilation in the ratio formula, for this profile alone."""
    if type(a) not in (int, F) or a <= 1:
        raise ValueError('Public scale must exceed one')
    if A is not None and (type(A) not in (int, F) or A < a):
        raise ValueError('The public profile requires dilation at least a')
    a = F(a)
    d = min(2*a-1, (4*a+1)/3)
    return d if A is None else min(d, F(A))


def generators(a, d):
    # (scale, smallest target difference, largest difference, signal bound)
    # The first four generators include the two individual signed sections.
    return [(0, 0, 0, (0,)), (1, 1, 1, (1,)), (1, -1, -1, (-1,)),
            (1, -1, 1, (0,)), (a, 0, 0, (-1, 1)), (2*a, 0, 0, (-2, 2)),
            (d, -1, 1, (-1, 1)), (2*d, -1, 1, (-2, 2))]


def supporting(a, d, slope):
    # All extreme pairs (difference, signal) at each generating set.
    # Nesting only increases the left side. Check reflected forms too.
    M, ell = (1+d)/2, (d-1)/2
    for t, lo, hi, signals in generators(a, d):
        for delta, w, sign in product((lo, hi), signals, (-1, 1)):
            if t + sign*ell*delta < M + slope*(sign*w-1):
                return False
    return True


def public_projection(a, d):
    # Scalar joint generators, written as (scale, reading, signal).
    # D_ij contains the entire constant shift segment, so each projection
    # spans [v-1,v+1]. The terminal constant vectors span [-2,2].
    def corners(t, lo, hi, values):
        return {(t, y, z) for y in (lo, hi) for z in values}
    for v in (0, 1):
        early = {(0, 0, 0)}
        early |= corners(1, v-1, v+1, [1])
        early |= corners(1, -v-1, -v+1, [-1])
        early |= corners(1, -2, 2, [0])
        base = early | corners(a, -2, 2, [-1, 1]) | corners(2*a, -2, 2, [-2, 2])
        delayed = base | corners(d, -2, 2, [-1, 1]) | corners(2*d, -2, 2, [-2, 2])
        assert all(any(T <= t and (Y, Z) == (y, z) for T, Y, Z in base)
                   for t, y, z in delayed)
        # At the extreme face y=-2 the public lower bound on a is sharp.
        assert min(t for t, y, z in delayed if y == -2 and z == 1) == a
        assert all(t >= a*z for t, y, z in delayed if y == -2)
        # Every terminal reading is already in C, available at scale 1.
        assert all(t >= 1 or (t, y, z) == (0, 0, 0) for t, y, z in delayed)


def mixture(points, weights):
    assert sum(weights) == 1 and min(weights) >= 0
    return tuple(sum(q*x for q, x in zip(weights, col)) for col in zip(*points))


def upper(a):
    # Coordinates (scale, y_i, y_j, signal) on a cross-pair.
    for sign in (-1, 1):
        terminal = (2*a, 0, 0, 2*sign)
        pair = mixture([(0, 0, 0, 0), terminal], [F(1, 2)]*2)
        assert pair == (a, 0, 0, sign)
        tri = mixture([(1, 0, -sign, sign), (1, sign, 2*sign, 0),
                       (2*a, -sign, -sign, 2*sign)], [F(1, 3)]*3)
        assert tri == ((2+2*a)/3, 0, 0, sign)
        for point in (pair, tri):
            for u in (F(1, 10), F(1, 10**6)):
                t, x, y, z = mixture([point, terminal], [1-u, u])
                assert x == y == 0 and sign*z > 1 and t > point[0]


def check(a, A):
    d = cap(a, A)
    M, ell = (1+d)/2, (d-1)/2
    public_projection(a, d)
    upper(a)
    unrestricted = min(a, (2+2*a)/3)
    assert M == (unrestricted if A is None else min((1+A)/2, unrestricted))
    assert d >= a
    assert supporting(a, d, max(M, d-1))
    # The original slope also works for the shorter deformation interval.
    if d <= (4*a-1)/3:
        assert supporting(a, d, d)
    # The product at one includes signal one, target difference minus one.
    assert M+ell == d
    assert mixture([(1, 1, 0, 1), (d, -1, 0, 1)], [F(1, 2)]*2) == (M, 0, 0, 1)


def one_scale(a):
    # Original graph, plus (3a,0,+/-3). The original supporting slope is a.
    # |w| <= t holds throughout; the product at one transfers to a as before.
    # Only the appended positive point has w=3. Thus any finite-scale
    # section with w=3 has all readings zero, precluding global transfer.
    M = (1+a)/2
    assert supporting(a, a, a)
    for sign in (-1, 1):
        assert 3*a >= abs(3*sign)
        assert 3*a >= M+a*(3*sign-1)
    assert max(max(z) for _, _, _, z in generators(a, a)) == 2 < 3
    assert 3*a > 2*a > a > 1


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    cases = 0
    values = [F(101, 100), F(5, 4), F(3, 2), F(199, 100), F(2), F(201, 100),
              F(9, 4), F(3), F(7), F(101)]
    for a in values:
        one_scale(a)
        end = cap(a)
        short = (4*a-1)/3
        for A in [a, (a+short)/2, short, (short+end)/2, end, end+1, None]:
            check(a, A)
            cases += 1
    print('PASS ', cases, 'fixed-profile checks and', len(values), 'single-scale examples')
    for A in (F(3), F(11, 3), F(13, 3), None):
        d = cap(3, A)
        print('a = 3, six probes, A =', A, 'D =', d, 'optimal ratio', 1+(d-1)*F(4, 9))
