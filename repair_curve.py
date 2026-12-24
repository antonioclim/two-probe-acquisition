"""One price ordering for the entire exact-quota bill at fixed ceiling.

Function curve returns (quote, cells) where quote(m) evaluates the bill
and cells lists (left, right, bill) for each singleton or open interval.
Equal endpoints identify singletons. None means infeasible. As elsewhere,
use Fraction or integer inputs. This module imports repair_exact.py.
"""
from fractions import Fraction as F
from itertools import accumulate
from math import ceil, floor
from heapq import merge
from repair_exact import fixed


def curve(h, g, b, a, s, w, prices):
    if any(type(x) is not int or x < 1 for x in (h, g, b)) or b < 2:
        raise ValueError('Group sizes')
    if not all(type(x) in (int, F) for x in (a, s, w)):
        raise ValueError('Use integers or Fraction')
    a, s, w = map(F, (a, s, w))
    if not (a > 1 and F(1, 2) <= s < 1 and 0 <= w < F(1, 2)):
        raise ValueError('Calibration or ceiling outside the domain')
    r = h+g
    for (i, j), c in prices.items():
        if not (type(i) is int and type(j) is int and 1 <= i < j <= r+b
                and type(c) in (int, F) and c >= 0):
            raise ValueError('Use ordered labels and non-negative exact prices')
    r, L = h+g, 2*s/(1-s)
    p, t, k = 1-2*w, min(1-2*w, 2*w/L), (a+1)/(a+1+L)
    B = range(r+1, r+b+1)
    W = range(h+1, r+1)
    C = [sum(prices.get((i, j), 0) for j in B) for i in range(1, h+1)]
    S = [min(prices.get((i, j), 0) for j in W) for i in range(1, h+1)]
    base = sum(C)+sum(prices.get((i, j), 0) for i in W for j in B)
    if t == p:
        idx = sorted(range(h), key=lambda i: S[i]-C[i])
        ps = list(accumulate((S[i]-C[i] for i in idx), initial=0))
        lo = list(accumulate((C[i] for i in idx), min))
        hi = list(accumulate((S[i] for i in idx[::-1]), min))[::-1]
        z = sum(S[i] < C[i] for i in idx)
    else:
        ps = list(accumulate(sorted(S), initial=0))

    def quote(m):
        if type(m) not in (int, F) or not 0 <= m <= 1:
            raise ValueError('Quota')
        m = F(m)
        d = max(F(0), (r*b*p+m-1)/b)
        if not t or d > k*m or d > h*t:
            return None
        u = max(int(m > 0), ceil(d/t))
        if t < p:
            return base+ps[u]
        v = min(h, floor(k*m/p))
        if u <= v:
            return base+ps[min(v, max(z, u))]
        assert u == v+1
        return base+min(ps[v]+hi[v], ps[v+1]+lo[v])

    ends = [F(0), F(1)]
    if b*k != 1:
        ends = sorted(ends+[(1-r*b*p)/(1-b*k)])
    grid = merge(ends, (1-r*b*p+b*i*t for i in range(h+1)),
                 (i*p/k for i in range(h+1) if p == t))
    cells = []
    left = None
    for x in grid:
        if not 0 <= x <= 1 or x == left:
            continue
        if left is not None:
            cells.append((left, x, quote((left+x)/2)))
        cells.append((x, x, quote(x)))
        left = x
    return quote, cells


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    cases = cells_n = checks = 0
    for h in range(1, 8):
        for a, s in [(F(3), F(2, 3)), (F(5), F(4, 5)), (F(2), F(19, 20))]:
            for w in [F(0), F(5, 12), F(91, 200), F(49, 100), s/(1+s)]:
                args = (h, 1, 2, a, s, w,
                        {(i, j): F((i*j+1) % 7, i+j)
                         for i in range(1, h+2) for j in range(h+1, h+4)
                         if i < j})
                quote, cells = curve(*args)
                cases += 1
                cells_n += len(cells)
                for lo, hi, c in cells:
                    for m in {lo+(hi-lo)*j/4 for j in range(1, 4)}:
                        plan = fixed(*args, m)
                        assert c == quote(m) == (plan[0] if plan else None)
                        checks += 1
    print('PASS  curves', cases, 'cells', cells_n, 'comparisons', checks)
    costs = {(1, 4): 3, (2, 4): 2, (1, 3): 1, (2, 3): 4}
    _, cells = curve(2, 1, 2, 3, F(2, 3), F(5, 12), costs)
    assert [c for lo, hi, c in cells] == [5, 6, 3, 7, 5, None, None]
    for lo, hi, c in cells:
        print(str(lo) if lo == hi else '('+str(lo)+', '+str(hi)+')',
              c if c is not None else 'infeasible')

