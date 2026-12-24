"""Exact budget-component checks for Section 5.6 and Supplement D10.

Run with python3 -B Checks/budget11.py. Only the standard library is used.
The oracle projects individual purchase probabilities by Fourier--Motzkin
elimination. It imports no solver or project code. Equal menu types share a
projection by permutation symmetry, but their prices are evaluated separately.
These finite tests concern the inequalities (11), not the profile geometry.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import gcd


def require(test, *context):
    if not test:
        raise AssertionError(context)


def project(h, g, b, a, s, w, modes):
    """Project (11) to m. C = cross only, S = substitute only, M = both.

    Retain one available substitute per covered coordinate. Any substitute
    split can be combined on it without changing the quota or any row score.
    All weak and strong cross-pair probabilities are individual variables.
    Spare mass always has an available weak cross-pair as a destination.
    """
    k = (a + 1) * (1 - s) / ((a + 1) * (1 - s) + 2 * s)
    lam = s / (1 + s)
    # First gb weak, then hb strong cross-pairs, then h substitutes and m.
    r = h + g
    n = r * b + h
    rows = set()

    def add(terms, rhs):
        row = [0] * (n + 2)
        for i, c in terms.items():
            row[i] = c
        row[-1] = rhs
        den = 1
        for c in row:
            den *= c.denominator // gcd(den, c.denominator)
        rows.add(tuple(int(c * den) for c in row))

    for i in range(n):
        add({i: -1}, 0)
    add(dict.fromkeys(range(n), 1), 1)
    for sign in (-1, 1):
        add({**dict.fromkeys(range(r*b, n), sign), n: -sign}, 0)
    for j in range(g * b):
        add({j: -1}, 2*w - 1)
    for i, mode in enumerate(modes):
        x = r*b + i
        if mode == 'C':
            add({x: 1}, 0)
        for j in range((g+i)*b, (g+i+1)*b):
            if mode == 'S':
                add({j: 1}, 0)
            add({j: -1, x: -k}, 2*w - 1)
            add({j: -lam}, w - lam)

    # Rows are (coefficients, upper bound) with integer entries throughout.
    # Eliminate a coordinate's substitute immediately after its cross-pairs.
    order = list(range(g*b))
    for i in range(h):
        order.extend(range((g+i)*b, (g+i+1)*b))
        order.append(r*b+i)
    order.extend((n, n+1))
    rows = {tuple(row[j] for j in order) for row in rows}
    for _ in range(n):
        pos, neg, rest = [], [], set()
        for row in rows:
            if row[0] > 0:
                pos.append(row)
            elif row[0] < 0:
                neg.append(row)
            else:
                rest.add(row[1:])
        for upper in pos:
            for lower in neg:
                v = tuple(upper[0]*y - lower[0]*x
                          for x, y in zip(upper[1:], lower[1:]))
                if not any(v[:-1]):
                    if v[-1] < 0:
                        return None
                    continue
                d = gcd(*v)
                rest.add(tuple(z//d for z in v))
        # Keep the tightest of the inequalities with parallel normals.
        tight = {}
        for row in rest:
            d = gcd(*row[:-1])
            key = tuple(z//d for z in row[:-1])
            if key not in tight or row[-1]*tight[key][0] < tight[key][1][-1]*d:
                tight[key] = (d, row)
        rows = [row for d, row in tight.values()]
    lo, hi = Q(0), Q(1)
    for c, rhs in rows:
        if c < 0:
            lo = max(lo, Q(rhs, c))
        elif c > 0:
            hi = min(hi, Q(rhs, c))
        elif rhs < 0:
            return None
    return (lo, hi) if lo <= hi else None


def predicted(h, g, b, a, s, w, modes):
    """Closed interval from the menu-count inequalities in D10."""
    L = 2*s/(1-s)
    k = (a+1)/(L+a+1)
    p = 1-2*w
    t = min(p, 2*w/L)
    d = 1-(h+g)*b*p
    alpha = 1-b*k
    u, v = h-modes.count('C'), modes.count('S')
    if u == 0:
        return (Q(0), Q(0)) if d >= 0 else None
    if (v and t < p) or (alpha == 0 and d < 0):
        return None
    lo, hi = v*p/k, min(Q(1), d+u*b*t)
    if alpha > 0:
        hi = min(hi, d/alpha)
    if alpha < 0:
        lo = max(lo, d/alpha)
    return (lo, hi) if lo <= hi else None


def components(intervals):
    result = []
    for lo, hi in sorted(intervals):
        if not result or lo > result[-1][1]:
            result.append((lo, hi))
        elif hi > result[-1][1]:
            result[-1] = (result[-1][0], hi)
    return tuple(result)


def equality_range(h, g, b, a, s, w, prices, weak):
    """Return the half-open budget interval giving h+1 components, if any."""
    L = 2*s/(1-s)
    p = 1-2*w
    step, saving = p*(L+a+1)/(a+1), b*p
    d = 1-(h+g)*saving
    if p > 2*w/L or min(d, d+h*(saving-step)) < 0:
        return None
    if any(d+v*saving >= (v+1)*step for v in range(1, h)):
        return None
    left = weak + max(map(sum, zip(*prices)))
    right = weak + sum(map(min, prices)) + min(map(max, prices))
    return (left, right) if left < right else None


def test_instance(params, grid, stats):
    h, g, b, a, s, w = params
    stats['profiles'] += 1
    bound = 1 if w < s/(1+s) else h+1
    oracle = {}
    for modes in combinations_with_replacement('CMS', h):
        interval = project(*params, modes)
        require(interval == predicted(*params, modes), params, modes, interval)
        oracle[modes] = interval
        stats['projections'] += 1
    menus = [(m, oracle[tuple(sorted(m))]) for m in product('CMS', repeat=h)]
    for prices, weak in grid:
        stats['curves'] += 1
        stats['menus'] += len(menus)
        events = {0: []}
        for modes, interval in menus:
            if interval is None:
                continue
            cost = weak + sum((c if mode != 'S' else 0) +
                              (z if mode != 'C' else 0)
                              for (c, z), mode in zip(prices, modes))
            events.setdefault(cost, []).append(interval)
        sharp = equality_range(*params, prices, weak)
        # Sorted distinct menu costs and zero represent all real budgets >= 0.
        # Include the predicted transition values to detect spurious changes.
        if sharp:
            for endpoint in sharp:
                events.setdefault(endpoint, [])
        union = ()
        for budget, added in sorted(events.items()):
            union = components([*union, *added])
            n = len(union)
            full = sharp is not None and sharp[0] <= budget < sharp[1]
            require(n <= bound and (n == h+1) == full,
                    params, prices, weak, budget, union, sharp)
            stats['budget levels'] += 1
            stats['equality levels'] += int(full)
            stats['empty levels'] += int(n == 0)
            stats['nondegenerate equality levels'] += int(
                full and any(lo < hi for lo, hi in union))
        if (g, b, a, s, w) == (2, 2, 3, Q(2, 3), Q(2*(h+2)-1, 4*(h+2))) \
                and prices == ((1, 1),)*h and weak == 0:
            points = tuple((Q(j, h+2),)*2 for j in range(h+1))
            require(components(events[h]) == points, h, events)
            require(components(events[h+1]) == ((Q(0), Q(h, h+2)),) and min(k for k in events if k) == h,
                    h, events)
            stats['sharpness examples'] += 1


def main():
    stats = Counter()
    for h in range(1, 5):
        # Exhaustive unordered coordinate-price multisets for h <= 3.
        grid = [(prices, 1) for prices in combinations_with_replacement(
            list(product(range(3), repeat=2)), h)] if h <= 3 else []
        grid.extend([(((1, 1),)*h, 0), (((0, 0),)*h, 0),
                     (tuple((i+2, h+1-i) for i in range(h)), 3)])
        cases = [(2, 2, 3, Q(2, 3)), (1, 2, 2, Q(1, 2)),
                 (1, 2, 2, Q(4, 5)), (2, 3, 5, Q(4, 5)),
                 (1, 2, 3, Q(3, 4)), (1, 3, 3, Q(4, 5))]
        for g, b, a, s in cases:
            r = g+h
            c, lam = Q(r*b-1, 2*r*b), s/(1+s)
            L = 2*s/(1-s)
            k = (a+1)/(L+a+1)
            for w in sorted({Q(0), lam, c, c-Q(1, 500), c+Q(1, 500),
                             (c+lam)/2, (c+Q(1, 2))/2, Q(499, 1000),
                             (1-1/(g*b+h/k))/2, (1-1/(r*b+1/k))/2}):
                if h <= 3 or (cases[0] == (g, b, a, s) and w == c):
                    test_instance((h, g, b, Q(a), s, w), grid, stats)
    test_instance((2, 1, 2, Q(3), Q(2, 3), Q(5, 12)), [(((3, 1), (2, 4)), 0)], stats)
    test_instance((3, 1, 3, Q(5), Q(4, 5), Q(91, 200)),
                  [(((4, 6), (9, 10), (3, 8)), 0)], stats)
    require(stats['sharpness examples'] == 4, stats)
    for name in sorted(stats):
        print(f'{name} = {stats[name]}')
    print('PASS  Exact menu projections, budget components and equality conditions.')


if __name__ == '__main__':
    main()
