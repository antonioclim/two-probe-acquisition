"""Exact six-probe examples. Probe 1 is strong, 2 and 3 are weak, B = {4,5,6}.
The reading geometry has s = 4/5. Each choice of a defines a separate profile.
"""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from io import StringIO
from itertools import combinations
import json
from pathlib import Path
import sys

ZERO, ONE, HALF, LAM = F(0), F(1), F(1, 2), F(4, 9)
SUB = ('12', '13')
STRONG = ('14', '15', '16')
WEAK = tuple(i+j for i in '23' for j in '456')
RELEVANT = SUB + STRONG + WEAK
ALL = ('-', *'123456', *(''.join(p) for p in combinations('123456', 2)))
TABLES = Path(__file__).resolve().parent / 'Tables'


def require(ok, *info):
    if not ok:
        raise ArithmeticError(*info)


def scores(k, q):
    """The twelve compatible affine forms in (D1), evaluated exactly."""
    mass = sum(q.get(p, ZERO) for p in SUB)
    ordinary = {p: (ONE-q.get(p, ZERO)-(k*mass if p in STRONG else ZERO))/2
                for p in STRONG+WEAK}
    return {**ordinary, **{p+'*': LAM*(1-q.get(p, ZERO)) for p in STRONG}}


@lru_cache(maxsize=32)
def exposed(k):
    """Certify each essential row or its domination on the full simplex."""
    C = 6+1/k
    w = (1-1/C)/2
    count = 0

    def unique(row, q):
        require(sum(q.values()) == 1 and min(q.values()) >= 0, 'lottery')
        values = scores(k, q)
        win = values.pop(row)
        require(win > max(values.values()), 'exposure', row)

    for target in STRONG+WEAK:
        q = {p: F(1, 8) for p in STRONG+WEAK if p != target}
        unique(target, q)
        count += 1
        if target in WEAK:
            continue
        if w < LAM:
            # Start at the ordinary optimum on the face, then break ties
            # with a small admixture of the lottery above.
            t = (LAM-w)/2
            q = {p: t*x + ((1-t)/C if p in WEAK else ZERO) for p, x in q.items()}
            q['12'] = (1-t)/(C*k)
            unique(target+'*', q)
            count += 1
        else:
            # A convex combination of ordinary rows dominates this row
            # on all 22 pure columns, hence on their convex hull.
            for p in ALL:
                y = scores(k, {p: ONE})
                avg = (sum(y[u] for u in WEAK)+y[target]/k)/C
                require(y[target+'*'] <= avg, 'domination', p)
    require(count == 9+3*(9 > C), 'minimum number of rows')
    return count


def optimum(k, missing, quota):
    """Minimise the fixed-mass envelope by exact line intersections."""
    covered = not set(SUB) <= missing
    affected = bool(missing.intersection(STRONG))
    if quota is not None and not 0 <= quota <= 1:
        raise ValueError('Quota must be in [0,1].')
    if not covered and quota:
        raise ValueError('A positive quota requires an available substitute.')
    if missing.intersection(WEAK) or (affected and not covered):
        lines = [(HALF, ZERO)]
    else:
        # F, G and T from the aggregate quota problem, then the extra
        # constraints for a missing strong cross-pair in (D8).
        lines = [(LAM, (1-3*k)/18), (F(5, 12), F(1, 12)), (F(32, 75), F(4, 75))]
        if affected:
            lines += [(LAM, ZERO), (HALF, -k/2)]
    if quota is not None:
        grid = {quota}
    elif covered:
        grid = {ZERO, ONE}
        for (c, d), (e, f) in combinations(lines, 2):
            if d != f and 0 <= (x := (e-c)/(d-f)) <= 1:
                grid.add(x)
    else:
        grid = {ZERO}
    values = {m: max(c+d*m for c, d in lines) for m in grid}
    best = min(values.values())
    opt = [m for m in grid if values[m] == best]
    return best, min(opt), max(opt)


def solve(a, missing=frozenset(), quota=None):
    if a <= 1:
        raise ValueError('The scale factor must exceed one.')
    missing = set(missing)
    if missing.difference(RELEVANT):
        raise ValueError('Only the eleven relevant pairs may be excluded.')
    k = (a+1)/(a+9)
    w, lo, m = optimum(k, missing, quota)
    p = 1-2*w
    strong = max(ZERO, p-k*m, 1-w/LAM)
    avail = [x for x in SUB if x not in missing]
    q = {x: m/len(avail) for x in avail}
    q.update(dict.fromkeys(STRONG, strong))
    q.update(dict.fromkeys(WEAK, p))
    # With a restricted menu some budget may remain. Keep the quota fixed.
    dst = next((x for x in WEAK if x not in missing), '-')
    surplus = 1-sum(q.values())
    require(surplus >= 0, 'over budget')
    q[dst] = q.get(dst, ZERO)+surplus
    q = {x: v for x, v in q.items() if v}
    require(min(q.values()) > 0 and sum(q.values()) == 1 and not missing.intersection(q), 'menu')
    require(sum(q.get(x, ZERO) for x in SUB) == m, 'mass')
    losses = scores(k, q)
    require(max(losses.values()) == w, 'row maximum')
    return dict(a=a, excluded=sorted(missing), quota=quota, m_min=lo, m_max=m, loss=w,
                ratio=1+(a-1)*w, probabilities=q, row_losses=losses,
                minimum_rows_full_simplex=exposed(k))


def tables():
    designs = [['a', 'm_min', 'm_max', 'q12', 'q13', 'each_strong_cross',
                'each_weak_cross', 'loss', 'ratio']]
    menus = [['a', 'excluded', 'm_min', 'm_max', 'loss', 'ratio', 'ratio_increase']]
    rows = [['a', 'kappa', 'C1', 'L_plus_1', 'ordinary_loss_without_14',
             'lambda', 'minimum_rows_full_simplex']]
    for a in map(F, [2, 3, 5]):
        x = solve(a)
        q = x['probabilities']
        designs.append([a, x['m_min'], x['m_max'], *(q.get(p, ZERO) for p in SUB+('14', '24')),
                        x['loss'], x['ratio']])
        for ban in [(), ('12',), SUB, ('14',), STRONG, ('12', *STRONG), ('24',), (*SUB, '14')]:
            y = solve(a, ban)
            menus.append([a, ' '.join(ban) or 'none', y['m_min'], y['m_max'],
                          y['loss'], y['ratio'], y['ratio']-x['ratio']])
        k = (a+1)/(a+9)
        C = 6+1/k
        rows.append([a, k, C, 9, (1-1/C)/2, LAM, exposed(k)])
    for name, data in [('designs', designs), ('menus', menus), ('rows', rows)]:
        out = StringIO()
        csv.writer(out, lineterminator='\n').writerows(data)
        yield name, out.getvalue()


def check():
    for name, data in tables():
        path = TABLES / f'six_{name}.csv'
        require(path.read_text(encoding='ascii') == data, 'CSV mismatch', path.name)
        print('PASS ', path.name, len(data.splitlines())-1, 'data rows')
    for a, first, last, ratio, count in [
            (2, ZERO, ZERO, F(13, 9), 9),
            (3, ZERO, F(1, 3), F(17, 9), 9),
            (5, F(28, 109), F(28, 109), F(301, 109), 12)]:
        a = F(a)
        x = solve(a)
        require((x['m_min'], x['m_max'], x['ratio'], x['minimum_rows_full_simplex'])
                == (first, last, ratio, count), 'unrestricted', a)
        require(solve(a, ['12'])['ratio'] == ratio, 'one substitute')
        for m in {first, (first+last)/2, last}:
            require(solve(a, quota=m)['ratio'] == ratio, 'optimal interval')
        print(f'PASS  a={a} optimal m in [{first}, {last}] ratio={ratio} rows={count}')
    require(solve(F(5), SUB)['ratio']-F(301, 109) == F(16, 981), 'both substitutes')
    require(solve(F(3), STRONG)['ratio'] == F(17, 9), 'strong availability')
    require(solve(F(3), ['24'])['ratio'] == 2, 'weak availability')
    for case in [(F(1), (), None), (F(3), SUB, HALF), (F(3), (), F(-1)),
                 (F(3), (), F(2)), (F(3), ['56'], None)]:
        try:
            solve(*case)
        except ValueError:
            continue
        raise ArithmeticError('accepted invalid input', case)
    # Test every deletion mask against the unrestricted closed form.
    n = 0
    for a in map(F, [2, 3, 5]):
        k = (a+1)/(a+9)
        for mask in range(1 << len(RELEVANT)):
            ban = {p for j, p in enumerate(RELEVANT) if (mask >> j) & 1}
            if ban.intersection(WEAK) or (ban.intersection(STRONG) and set(SUB) <= ban):
                w = HALF
            elif ban.intersection(STRONG):
                w = max(LAM, (1-1/(6+1/k))/2)
            elif set(SUB) <= ban or a <= 3:
                w = LAM
            else:
                w = F(48, 109)
            require(solve(a, ban)['loss'] == w, 'menu', a, ban)
            n += 1
    print('PASS ', n, 'exact menu checks and five invalid inputs')


def rational(text):
    try:
        return F(text)
    except (ZeroDivisionError, ValueError):
        raise argparse.ArgumentTypeError('Use an integer, decimal or fraction.') from None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check', action='store_true', help='verify the stored tables and all deletion masks')
    mode.add_argument('--csv', choices=['designs', 'menus', 'rows'], help='recompute one table on stdout')
    mode.add_argument('--a', type=rational, help='scale factor greater than one')
    parser.add_argument('--exclude', nargs='+', choices=RELEVANT, default=[], help='remove these pairs')
    parser.add_argument('--quota', type=rational, help='fix the total mass on 12 and 13')
    args = parser.parse_args()
    if args.a is None and (args.exclude or args.quota is not None):
        parser.error('--exclude and --quota require --a')
    if len(set(args.exclude)) != len(args.exclude):
        parser.error('Each excluded pair must appear once.')
    if args.check:
        check()
    elif args.csv:
        sys.stdout.write(dict(tables())[args.csv])
    else:
        try:
            result = solve(args.a, args.exclude, args.quota)
        except ValueError as exc:
            parser.error(str(exc))
        print(json.dumps(result, indent=2, default=str))


if __name__ == '__main__':
    main()
