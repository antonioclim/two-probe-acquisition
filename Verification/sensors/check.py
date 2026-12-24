"""Standalone exact check, independent of generator and solver."""
from pathlib import Path
from fractions import Fraction as F
import csv, json
from itertools import product, combinations, permutations
from copy import deepcopy
here = Path(__file__).resolve().parent


def read(n):
    return json.loads((here / n).read_text(encoding='utf-8'))


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def scalar(x, y):
    return sum((u * v for u, v in zip(x, y, strict=True)))


def points():
    for u, v in product(range(-2, 3), repeat=2):
        r = range(max(-2, u - 1, v - 1), min(2, u + 1, v + 1) + 1)
        for t in product(r, repeat=3):
            yield ((u, v) + t)
C = set(points())
zero = (0,) * 5
edges = ['13', '14', '15', '23', '24', '25']
options = ['-'] + list('12345') + [''.join(p) for p in combinations('12345', 2)]


def col(y, Q):
    return tuple((y[int(i) - 1] for i in Q if i != '-'))


def neg(y):
    return tuple((-i for i in y))


def dual(c, r, w, y):
    return c[0] + c[1] * w + scalar(c[2:], y) <= r


def generators(s):
    G = {(0, 0, zero)}
    for y in C:
        G.update(((6, 2, y), (6, -2, y)))
        if s == 'P':
            G.update(((1, 1, y), (1, -1, y)))
            continue
        G.update(((1, 0, y), (3, 1, y), (3, -1, y)))
        i, j = col(y, s)
        if min(y[:2]) >= 0 and max((abs(t) for t in y[2:])) <= 1 and (i - j == 1):
            G.update(((1, 1, y), (1, -1, neg(y))))
    return G
worlds = {s: generators(s) for s in ['P'] + edges}


def geometry():
    require(len(C) == 167 and {neg(y) for y in C} == C, 'C')
    require(len(worlds['P']) == 669, 'P')
    reference = None
    for s, G in worlds.items():
        require(all(((r, -w, neg(y)) in G for r, w, y in G)), 'symmetry')
        require(all((abs(w) <= min(r, F(4 + r, 5), 2)
                and (r >= 1 or y == zero)
                and (y in C) for r, w, y in G)), 'outer projections')
        if s == 'P':
            continue
        D = {y for r, w, y in G if r == w == 1}
        require(len(D) == 20 and len(G) == 876, 'size')
        sig = [{(r, w, y[j]) for r, w, y in G} for j in range(5)]
        if reference is None:
            reference = sig
        require(reference == sig, 'scalar profile')
        for j in range(5):
            require({y[j] for y in D} == ({0, 1, 2} if j < 2 else {-1, 0, 1}), 'faces')
        require(all(((1, 0, y) in G for y in C)), 'Y')
        require(all(((r, w, y) in G for r, w in [(3, 1), (3, -1), (6, 2), (6, -2)] for y in C)), 'transfer')
        require(all((r + i - j >= 3 * w - 1 for r, w, y in G for i, j in [col(y, s)])), 'decoder')
        require(min((i - j for i, j in map(lambda y: col(y, s), C))) == -1, 'sharp dilation')


def check_one(s, Q, d):
    """Check all projected generators before removing any higher-cost columns."""
    G = worlds[s]
    H = {(r, w, *col(y, Q)) for r, w, y in G}
    cost = F(d['radius'])
    c = [F(x) for x in d['dual']]
    require(len(c) == 2 + len(col(zero, Q)) and c[1] > 0, 'dual slope')
    require(c[0] + c[1] == cost and all((dual(c, r, w, y) for r, w, *y in H)), 'dual inequality')
    require(d['columns'] == len({g[1:] for g in H}), 'column count')
    terms = [(F(l), tuple(t)) for l, *t in d['primal']]
    require(all((l > 0 and t in H for l, t in terms)) and sum((l for l, t in terms)) == 1, 'membership')
    require(tuple((sum((l * t[k] for l, t in terms)) for k in range(len(c)))) == (cost, 1) + col(zero, Q),
            'primal moments')
    require(cost == 1 + (s == Q) and d['safe'] is True and ((6, 2, zero) in G), 'critical scale')
    return len(G)


def verify(inp):
    cat, doc, game, table = inp
    require(cat['synthetic'] is True
            and cat['budget'] == 2
            and (cat['scale_factor'] == 3)
            and (F(cat['utility_base']) == F(1, 2))
            and (F(cat['utility_slope']) == F(1, 20))
            and (F(cat['tolerance']) == F(1, 10))
            and (len(cat['actions']) == 2)
            and ([(t['id'], t['cost'], t['group']) for t in cat['sensors']]
                 == [(i, 1, 'A' if i <= 2 else 'B') for i in range(1, 6)]), 'input')
    require(doc['inventory'] == {'C': len(C),
            'D': {s: 20 for s in edges},
            'generators': {s: len(G) for s, G in worlds.items()}},
            'inventory')
    rows = doc['radii']
    require(set(rows) == set(worlds) and all((set(v) == set(options) for v in rows.values())), 'coverage')
    n = sum((check_one(s, Q, rows[s][Q]) for s in rows for Q in options))
    require(table[0] == ['design', *['cost_' + str(i) for i in range(1, 6)], 'cost', 'product', *edges]
            and len(table) == 17, 'table')
    for Q, t in zip(options, table[1:]):
        costs = [int(i in Q) for i in '12345']
        require(t == [Q, *map(str, costs), str(sum(costs)), *['2' if s == Q else '1' for s in worlds]],
                'cost/radius')
    A = [[F(2 - (s == Q)) for Q in options] for s in edges]
    require(game['options'] == options
            and game['scenarios'] == edges
            and (A == [[F(x) for x in r] for r in game['matrix']]), 'matrix')
    require(game['dual'] == dict.fromkeys(edges, '1/6') and game['informed'] == {s: [s] for s in edges}, 'dual')
    require(game['value'] == '11/6'
            and game['pure'] == '2'
            and (min((sum(r) / 6 for r in zip(*A))) == F(11, 6)), 'lower')
    for rule, S in [('product_lex', ['12']), ('product_uniform', options[6:]), ('optimal', edges)]:
        obj = game['policies'][rule]
        q = obj['distribution']
        require(q == dict.fromkeys(S, str(F(1, len(S)))), 'lottery')
        z = {s: 2 - F(q.get(s, 0)) for s in edges}
        require(obj['losses'] == {s: str(v) for s, v in z.items()}
                and F(obj['worst']) == max(z.values())
                and (F(obj['ratio_of_means']) == 2 / (3 - max(z.values())))
                and (obj['after_draw'] == '2'), 'payoffs')
    return n


def decoder():
    """Test both signs near the two thresholds, using the first action for ties."""
    trace = []
    g = worlds['13']
    e = (1, 0, 0, 0, 0)
    for name, lambdas in [
        ('separation', [F(19, 20), 0, F(1, 20)]),
        ('threshold', [F(1, 2), F(1, 2), 0]),
        ('failure', [F(19, 40), F(19, 40), F(1, 20)])
    ]:
        pts = [(1, 1, e), (3, 1, neg(e)), (6, 2, zero)]
        require(all((p in g for p in pts)) and sum(lambdas) == 1, 'trace')
        r, w, *y = map(lambda t: scalar(lambdas, t), zip(*[(r, w, *y) for r, w, y in pts]))
        for sig in [1, -1]:
            z = tuple((sig * t for t in y))
            h = [F(1, 2) + sig * w / 20, F(1, 2) - sig * w / 20]
            losses = {}
            for Q in ['13', '23']:
                i, j = col(z, Q)
                act = 0 if i >= j else 1
                regret = max(h) - h[act]
                require((regret > F(1, 10)) == (sig < 0 and w > 1 and (i == j)), 'loss')
                losses[Q] = [str(i), str(j), act + 1, str(regret)]
            trace.append(dict(test=name, r=str(r), signal=str(sig * w), H=list(map(str, h)),
                    readings_action_regret=losses))
    return trace


def relabel():
    cuts = set()
    for p in permutations('12345'):

        def f(q):
            return ''.join(sorted((p[int(x) - 1] for x in q))) if q != '-' else '-'
        K = frozenset(map(f, edges))
        cuts.add(K)
        require(len(K) == 6
                and set(map(f, options)) == set(options)
                and all(((f(s) == f(Q)) == (s == Q) for Q in options for s in edges)), 'permutation')
    require(len(cuts) == 10, 'labelled cuts')
    return len(cuts)


if __name__ == '__main__':
    data = [read('catalogue.json'), read('radii.json'), read('game.json'),
            list(csv.reader((here / 'costs.tsv').read_text(encoding='utf-8').splitlines(),
            delimiter='\t'))]
    geometry()
    raw = verify(data)
    failed = {}
    for path, bad in [
        ((0, 'budget'), 3),
        ((1, 'radii', '13', '13', 'radius'), '3/2'),
        ((1, 'radii', '13', '13', 'dual', 1), '0'),
        ((1, 'radii', '13', '13', 'dual', 2), '99'),
        ((1, 'radii', '13', '13', 'primal', 0, 1), 77),
        ((1, 'radii', '13', '13', 'safe'), False),
        ((2, 'policies', 'optimal', 'distribution', '24'), '1/5'),
        ((2, 'dual', '13'), '1/7'),
        ((3, 2, 6), '0'),
        ((2, 'policies', 'optimal', 'after_draw'), '11/6')
    ]:
        copy = deepcopy(data)
        t = copy
        for key in path[:-1]:
            t = t[key]
        t[path[-1]] = bad
        try:
            verify(copy)
        except ArithmeticError as e:
            failed['/'.join(map(str, path))] = str(e)
        else:
            raise ArithmeticError(path)
    print(json.dumps(dict(programmes=112, generator_design_pairs=raw,
            relabelled_cuts=relabel(),
            rejected=failed, decoder=decoder()), indent=2))
