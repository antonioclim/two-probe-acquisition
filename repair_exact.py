"""Restoration with an exact quota by a single ordering.

Strong, weak and opposite-group labels are consecutive starting at 1.
All pairs can be restored. Prices are additive, one-off and non-negative.
A missing entry in the price dictionary denotes zero cost. Use integers
or Fraction, with pair keys (i,j) in increasing order.

Run as a standalone script. With --compare, add comparisons against
repair.py and repair_quota.py from the replication package.
"""
from fractions import Fraction as F
from itertools import product
from math import ceil, floor


def fixed(h, g, b, a, s, w, prices, m):
    """Minimum bill and attaining lottery, or None if infeasible."""
    if any(type(x) is not int or x < 1 for x in (h, g, b)) or b < 2:
        raise ValueError('Group sizes')
    if not all(type(x) in (int, F) for x in (a, s, w, m)):
        raise ValueError('Use integers or Fraction')
    a, s, w, m = map(F, (a, s, w, m))
    if not (a > 1 and F(1, 2) <= s < 1 and 0 <= w < F(1, 2)
            and 0 <= m <= 1):
        raise ValueError('Calibration, ceiling or quota outside the domain')
    r = h+g
    for (i, j), c in prices.items():
        if not (type(i) is int and type(j) is int and 1 <= i < j <= r+b
                and type(c) in (int, F) and c >= 0):
            raise ValueError('Use ordered labels and non-negative exact prices')
    if not w:
        return None
    L = 2*s/(1-s)
    k = (a+1)/(a+1+L)
    p, t = 1-2*w, min(1-2*w, 2*w/L)
    need = max(F(0), (r*b*p+m-1)/b)
    u = max(int(m > 0), ceil(need/t))
    if need > k*m or u > h:
        return None
    I, W, B = range(1, h+1), range(h+1, r+1), range(r+1, r+b+1)
    sub, full, link = {}, {}, {}
    for i in I:
        sub[i], link[i] = min((prices.get((i, j), 0), j) for j in W)
        full[i] = sum(prices.get((i, j), 0) for j in B)
    base = sum(full.values()) + sum(prices.get(e, 0) for e in product(W, B))
    sole, mixed = [], []
    if t < p:
        mixed = sorted(I, key=sub.get)[:u]
        bill = base+sum(sub[i] for i in mixed)
    else:
        v = min(h, floor(k*m/p))
        delta = {i: sub[i]-full[i] for i in I}
        order = sorted(I, key=delta.get)
        if u <= v:
            z = min(v, max(u, sum(d < 0 for d in delta.values())))
            sole = order[:z]
            bill = base+sum(delta[i] for i in sole)
        else:
            assert u == v+1
            first = sum(delta[i] for i in order[:v])
            x = min(order[v:], key=sub.get)
            y = min(order[:u], key=full.get)
            case1 = first+sub[x]
            case2 = first+delta[order[v]]+full[y]
            if case1 <= case2:
                sole, mixed = order[:v], [x]
            else:
                sole, mixed = [i for i in order[:u] if i != y], [y]
            bill = base+min(case1, case2)

    masses = dict.fromkeys(I, F(0))
    left = m
    for i in sole+mixed:
        masses[i] = min(t/k, left)
        left -= masses[i]
    if left:
        masses[(sole+mixed)[0]] += left
    q = dict.fromkeys(product(W, B), p)
    for i in I:
        q[i, link[i]] = masses[i]
        for j in B:
            q[i, j] = p-min(k*masses[i], t)
    q[h+1, r+1] += 1-sum(q.values())
    assert min(q.values()) >= 0 and sum(masses.values()) == m
    ans = {e: x for e, x in q.items() if x}
    assert sum(prices.get(e, 0) for e in ans) == bill
    return bill, ans


def supports(h, g, b, a, s, w, m):
    """Independent enumeration from the three witness radii.

    In a cell between zero and the crossing of the two lower bounds
    or above the crossing, total required probability is affine. Restrict
    zero masses to zero, and retain the zero floor wherever it was zero.
    Move to a minimum vertex of this cell, preserving a given total if
    requested. Required probability cannot rise and the support can
    only shrink. At most one mass is then away from the endpoints if
    the total is specified, and none otherwise. No count constraints
    or sorted prefixes are used here.
    """
    cap = 1+(a-1)*w
    best, other = (a+1)/F(2), 1+(a-1)*s/(1+s)
    subradius = 1+(a-1)*(1-s)/2
    cross = (best-cap)/(best-1)
    alt = max(F(0), (other-cap)/(other-1))
    slope = (best-best/subradius)/(best-1)
    knot = (cross-alt)/slope
    out = set()
    for bits in product((False, True), repeat=h-(m is not None)):
        masses = [knot if x else F(0) for x in bits]
        spare = None if m is None else m-sum(masses)
        if spare is not None and spare < 0:
            continue
        required = g*b*cross
        labels = []
        for x in masses+([] if spare is None else [spare]):
            f = max(alt, cross-slope*x)
            required += x+b*f
            labels.append((x > 0, f > 0))
        if required <= 1:
            if spare is None:
                out.add(tuple(labels))
            else:
                for i in range(h):
                    out.add(tuple(labels[:i]+labels[-1:]+labels[i:-1]))
    return out


def price(h, g, b, menu, costs):
    r = h+g
    I, W, B = range(1, h+1), range(h+1, r+1), range(r+1, r+b+1)
    c = sum(costs.get(e, 0) for e in product(W, B))
    for i, (use, buy) in zip(I, menu):
        if use:
            c += min(costs.get((i, j), 0) for j in W)
        if buy:
            c += sum(costs.get((i, j), 0) for j in B)
    return c


def verify(h, g, b, a, s, w, costs, m, plan):
    if plan is None:
        return
    c, q = plan
    r = h+g
    assert min(q.values()) > 0 and sum(q.values()) == 1
    assert sum(costs.get(e, 0) for e in q) == c
    sub = [sum(q.get((i, j), 0) for j in range(h+1, r+1))
           for i in range(1, r+1)]
    assert m is None or sum(sub) == m
    best, other = (1+a)/2, 1+(a-1)*s/(1+s)
    rs = 1+(a-1)*(1-s)/2
    for i in range(1, r+1):
        for j in range(r+1, r+b+1):
            x, y = sub[i-1], q.get((i, j), 0)
            assert y + best*(1-y-x+x/rs) <= 1+(a-1)*w
            if i <= h:
                assert y+other*(1-y) <= 1+(a-1)*w


def test(compare=False):
    if compare:
        import repair
        import repair_quota
    cases = feasible = free = free_ok = 0
    eps = F(1, 1000003)
    # The first threshold is w=lambda, the second is uniform sampling.
    # Include their immediate neighbours and exact multiples of the kink.
    for h, g, b, a, s in [
        (1, 1, 2, F(10001, 10000), F(1, 2)),
        (2, 2, 3, F(3), F(4, 5)),
        (3, 1, 3, F(5), F(4, 5)),
        (4, 2, 2, F(3), F(11, 12)),
        (5, 1, 2, F(19), F(6, 7)),
        (6, 2, 3, F(2), F(29, 30)),
        (7, 1, 2, F(49, 3), F(7, 8))
    ]:
        r = h+g
        lam, unif = s/(1+s), F(r*b-1, 2*r*b)
        ceilings = {F(0), F(1, 2)-eps, F(91, 200)}
        ceilings.update(x+d for x in [lam, unif] for d in [-eps, 0, eps])
        schedules = []
        for seed in range(5):
            n = r+b
            costs = {(i, j): F((i*j+seed*(3*i+j)) % (seed+1), 1+((i+j)*seed) % 4)
                     for i in range(1, n) for j in range(i+1, n+1)}
            schedules.append(costs)
        for w in sorted(ceilings):
            k = (a+1)*(1-s)/(2+(a-1)*(1-s))
            p = 1-2*w
            knot = (p-max(0, 1-w/lam))/k
            quotas = {F(0), F(1, 3), F(1, 2), F(1), F(21, 50)}
            quotas.update(j*knot+d for j in range(h+1) for d in [-eps, 0, eps]
                          if 0 <= j*knot+d <= 1)
            arg = (h, g, b, a, s, w)
            for m in [None]+sorted(quotas):
                menus = supports(*arg, m)
                for costs in schedules:
                    expected = min((price(h, g, b, menu, costs) for menu in menus),
                                   default=None)
                    if m is not None:
                        proposals = [fixed(*arg, costs, m)]
                        if compare:
                            proposals.append(repair_quota.fixed(*arg, costs, m))
                        cases += 1
                        feasible += expected is not None
                    elif compare:
                        proposals = [repair.cheapest(*arg, costs)]
                        free += 1
                        free_ok += expected is not None
                    else:
                        continue
                    for plan in proposals:
                        assert (plan[0] if plan else None) == expected, (arg, m, costs, plan)
                        verify(*arg, costs, m, plan)
    print('PASS  exact-quota cases', cases, 'feasible', feasible,
          'infeasible', cases-feasible)
    if compare:
        print('PASS  dynamic programme agreed on all fixed quotas')
        print('PASS  unrestricted cases', free, 'feasible', free_ok,
              'infeasible', free-free_ok)


def isolated():
    # Prices in the order C1, C2, S1, S2. Each C is the price
    # of one missing cross-pair, the second is already available.
    costs = {(1, 4): 3, (2, 4): 2, (1, 3): 1, (2, 3): 4}
    args = (2, 1, 2, F(3), F(2, 3), F(5, 12))
    eps = F(1, 1000003)
    for m, target in [(F(0), 5), (eps, 6), (F(1, 6), 6),
                      (F(1, 3)-eps, 6), (F(1, 3), 3),
                      (F(1, 3)+eps, 7), (F(1, 2), 7),
                      (F(2, 3)-eps, 7), (F(2, 3), 5),
                      (F(2, 3)+eps, None), (F(1), None)]:
        sol = fixed(*args, costs, m)
        assert (sol[0] if sol else None) == target
        assert min((price(2, 1, 2, menu, costs)
                    for menu in supports(*args, m)), default=None) == target
        verify(*args, costs, m, sol)
    print('PASS  isolated minimum at 1/3, eleven quota probes')


if __name__ == '__main__':
    import argparse
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compare', action='store_true',
                        help='also cross-check the previous algorithms')
    opts = parser.parse_args()
    args = (3, 1, 3, 5, F(4, 5), F(91, 200))
    prices = {(1, 5): 4, (2, 5): 9, (3, 5): 3,
              (1, 4): 6, (2, 4): 10, (3, 4): 8}
    for m, target in [(F(0), None), (F(21, 50), 19), (F(1, 2), 27)]:
        sol = fixed(*args, prices, m)
        assert (sol[0] if sol else None) == target
        print('Quota', m, 'minimum bill', target if sol else 'infeasible')
    isolated()
    test(opts.compare)
