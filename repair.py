"""Cheapest restoration at a fixed normalised ceiling, without a quota.

Use one-based labels. Strong probes come first, then weak probes, then B.
Prices are one-off, additive and non-negative. Include unavailable pairs
with a positive repair price. All omitted prices are zero. Every link is
repairable. Only purchases with positive lottery mass need to be paid for.
Use exact integers or fractions, never floats. Run this file with --check
for the exhaustive tests or without arguments for the seven-probe example.
"""
from fractions import Fraction as F
from itertools import product


def cheapest(h, g, b, a, s, w, prices):
    """Return (minimum expenditure, feasible lottery) or None if infeasible.

    h, g, b are the counts of strong, weak and opposite-group probes.
    a is the transfer factor, s the weak reading bound and w a normalised
    loss ceiling in [0,1/2). Prices map ordered pairs (i,j), i<j, to costs.
    """
    if any(type(n) is not int or n < 1 for n in (h, g, b)) or b < 2:
        raise ValueError('Group sizes')
    if not all(type(v) in (int, F) for v in (a, s, w, *prices.values())):
        raise ValueError('Use integers or Fraction')
    a, s, w = map(F, (a, s, w))
    if not (a > 1 and F(1, 2) <= s < 1 and 0 <= w < F(1, 2)):
        raise ValueError('Calibration or ceiling outside the domain')
    r = h + g
    I, W, B = range(1, h+1), range(h+1, r+1), range(r+1, r+b+1)
    if any(not (type(i) is int and type(j) is int and 1 <= i < j <= r+b and v >= 0)
           for (i, j), v in prices.items()):
        raise ValueError('Use ordered labels and non-negative prices')
    L = 2*s/(1-s)
    kappa = (a+1)/(L+a+1)
    p = 1-2*w
    t = min(p, 2*w/L)
    bill = sum(prices.get((i, j), 0) for i in (*I, *W) for j in B)
    options = []
    for i in I:
        sub, k = min((prices.get((i, k), 0), k) for k in W)
        avoided = sum(prices.get((i, j), 0) for j in B) if t == p else 0
        options.append((sub-avoided, i, k))
    options.sort()
    candidates = []
    for count in range(h+1):
        if r*b*p+count*t*(1/kappa-b) <= 1:
            candidates.append((bill, count))
        if count < h:
            bill += options[count][0]
    if not candidates:
        return None
    expense, count = min(candidates)
    lottery = dict.fromkeys(product((*I, *W), B), p)
    for _, i, k in options[:count]:
        lottery[i, k] = t/kappa
        for j in B:
            lottery[i, j] -= t
    lottery[h+1, r+1] += 1-sum(lottery.values())
    return expense, {e: x for e, x in lottery.items() if x}


def check_lottery(plan, h, g, b, a, s, w, prices):
    """Price the support and evaluate each model directly from witness radii."""
    a, s, w = map(F, (a, s, w))
    money, q = plan
    assert min(q.values()) > 0 and sum(q.values()) == 1
    assert sum(prices.get(e, 0) for e in q) == money
    r = h+g
    for i in range(1, r+1):
        for j in range(r+1, r+b+1):
            for relaxed in ([False, True] if i <= h else [False]):
                best = 1+(a-1)*s/(1+s) if relaxed else (1+a)/2
                ratios = F(0)
                for e, x in q.items():
                    radius = F(1)
                    if e == (i, j):
                        radius = best
                    elif not relaxed and i <= h and e[0] == i and h < e[1] <= r:
                        radius += (a-1)*(1-s)/2
                    ratios += x*best/radius
                assert ratios <= 1+(a-1)*w


def example():
    case = (3, 1, 3, 5, F(4, 5), F(91, 200))
    prices = {(1, 5): 4, (2, 5): 9, (3, 5): 3,
              (1, 4): 6, (2, 4): 10, (3, 4): 8}
    plan = cheapest(*case, prices)
    check_lottery(plan, *case, prices)
    bill, lottery = plan
    assert bill == 19 and lottery[1, 4] == lottery[2, 4] == F(21, 100)
    assert lottery[4, 5] == F(13, 100)
    print('Minimum expenditure', bill, 'at expected ratio ceiling', 1+4*case[5])
    print('Paid repairs', sorted(e for e in lottery if prices.get(e, 0)))
    for (i, j), q in sorted(lottery.items()):
        print('Pair', i, j, 'probability', q)


def exhaustive(h, g, b, a, s, w):
    """Compare sorting against all repaired subsets for every initial menu.

    For a fixed installed subset check the individual probability floors.
    Between successive breakpoints of a single strong coordinate the mass
    required is affine. Enumerate the feasible breakpoints, then take the
    minimum over all supersets by a subset dynamic programme.
    """
    a, s, w = map(F, (a, s, w))
    r = h+g
    I, W, B = range(1, h+1), range(h+1, r+1), range(r+1, r+b+1)
    edges = list(product((*I, *W), B))+list(product(I, W))
    costs = [1+(13*j+7*i+11*i*j) % 17 for i, j in edges]
    p, lam = 1-2*w, s/(1+s)
    k = (a+1)*(1-s)/(2+(a-1)*(1-s))

    def feasible(menu):
        if any((z, j) not in menu for z in W for j in B):
            return False
        total = g*b*p
        for i in I:
            knots = {0}
            if any((i, z) in menu for z in W):
                knots.update([1, p/k, (p-1+w/lam)/k])
            mass = []
            for m in knots:
                if 0 <= m <= 1:
                    floor = max(0, p-k*m, 1-w/lam)
                    if floor == 0 or all((i, j) in menu for j in B):
                        mass.append(m+b*floor)
            if not mass:
                return False
            total += min(mass)
        return total <= 1

    menus = [{e for i, e in enumerate(edges) if mask >> i & 1}
             for mask in range(1 << len(edges))]
    price = dict(zip(edges, costs))
    paid = [sum(price[e] for e in menu) for menu in menus]
    cap = sum(costs)+1
    best = [x if feasible(menu) else cap for menu, x in zip(menus, paid)]
    for bit in range(len(edges)):
        for mask in range(len(best)):
            best[mask] = min(best[mask], best[mask | (1 << bit)])
    checked = set()
    for menu, before, after in zip(menus, paid, best):
        prices = {e: price[e] for e in edges if e not in menu}
        plan = cheapest(h, g, b, a, s, w, prices)
        if after == cap:
            assert plan is None
        else:
            assert plan is not None and plan[0] == after-before
            assert sum(prices.get(e, 0) for e in plan[1]) == plan[0]
            key = tuple(sorted(plan[1].items()))
            if key not in checked:
                check_lottery(plan, h, g, b, a, s, w, prices)
                checked.add(key)
    return len(menus)


def test():
    examples = [
        (1, 2, 3, 3, F(4, 5), F(4, 9)),
        (1, 2, 3, 5, F(4, 5), F(48, 109)),
        (1, 2, 3, 2, F(4, 5), F(13, 29)),
        (2, 1, 2, 3, F(4, 5), F(11, 25)),
        (2, 1, 2, 3, F(4, 5), 0),
        (2, 2, 2, 7, F(1, 2), F(2, 5)),
        (3, 1, 2, 2, F(4, 5), F(9, 20)),
        (3, 1, 2, 5, F(1, 2), F(2, 5)),
        (3, 1, 3, 5, F(4, 5), F(91, 200)),
    ]
    total = 0
    for case in examples:
        count = exhaustive(*case)
        total += count
        print('PASS ', *case, 'initial menus', count, flush=True)
    for args in [(0, 1, 2, 3, F(1, 2), 0, {}),
                 (1, 1, 2, 3, F(1, 3), 0, {}),
                 (1, 1, 2, 3, F(1, 2), F(1, 2), {}),
                 (1, 1, 2, 3, F(1, 2), 0, {(1, 4): -1}),
                 (1, 1, 2, 3, F(1, 2), 0, {(4, 1): 2}),
                 (1, 1, 2, 3, 0.5, 0, {})]:
        try:
            cheapest(*args)
        except ValueError:
            continue
        raise AssertionError('Invalid input accepted')
    print('PASS ', total, 'menu and calibration cases and six invalid inputs')


if __name__ == '__main__':
    import argparse
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='also run all exact tests')
    args = parser.parse_args()
    example()
    if args.check:
        test()
