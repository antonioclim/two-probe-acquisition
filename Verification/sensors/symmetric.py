"""Exact certificates for sensor radii and the resulting game.
Python 3.11+, NumPy and SciPy/HiGHS. Examples are synthetic. No network.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product, combinations
import argparse, csv, io, json
from scipy.optimize import linprog
HERE = Path(__file__).resolve().parent


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def label(J):
    return ''.join((str(i + 1) for i in J)) or '-'


def build():
    """Enumerate all integer generators and all feasible purchases at unit cost."""
    data = json.loads((HERE / 'catalogue.json').read_text(encoding='utf-8'))
    costs = [s['cost'] for s in data['sensors']]
    a = data['scale_factor']
    B = data['budget']
    A = [i for i, s in enumerate(data['sensors']) if s['group'] == 'A']
    R = [i for i, s in enumerate(data['sensors']) if s['group'] == 'B']
    check(a > 1
            and 2 * Q(data['utility_slope']) == Q(data['tolerance'])
            and (Q(data['utility_base']) == Q(1, 2))
            and (len(costs) == 5), 'specification')
    Qs = [J for k in range(6) for J in combinations(range(5), k) if sum((costs[j] for j in J)) <= B]
    targets = list(product(A, R))
    v = tuple((int(i in A) for i in range(5)))
    C = [y for y in product(range(-2, 3), repeat=5) if all((abs(y[i] - y[j]) <= 1 for i, j in targets))]
    box = [y for y in C if max((abs(x - c) for x, c in zip(y, v))) <= 1]
    D = {label((i, j)): [y for y in box if y[i] - y[j] >= 1] for i, j in targets}
    origin = (0, 0, (0,) * 5)
    common = [origin] + [(r, w, y) for r, w in [(1, 0), (a, 1), (a, -1), (2 * a, 2), (2 * a, -2)] for y in C]
    worlds = {'P': [origin] + [(r, w, y) for r, w in [(1, 1), (1, -1), (2 * a, 2), (2 * a, -2)] for y in C]}
    for name, F in D.items():
        worlds[name] = common + [(1, w, tuple((w * x for x in y))) for w in (-1, 1) for y in F]
    inventory = {
        'C': len(C),
        'D': {n: len(f) for n, f in D.items()},
        'generators': {n: len(g) for n, g in worlds.items()}
    }
    return (data, Qs, worlds, inventory)


def rational(v):
    return Q(float(v)).limit_denominator(10 ** 6)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)))


def solve_radius(g, J):
    # Subtract opposing readings by central symmetry. Normalise w to 1.
    # Columns are (1, w, y|J). Keep only the lowest scale for each column.
    best = {}
    for r, w, y in g:
        col = (1, w) + tuple((y[i] for i in J))
        if col not in best or r < best[col]:
            best[col] = r
    rhs = (1, 1) + (0,) * len(J)
    cols = sorted(best)
    lp = linprog([best[c] for c in cols], A_eq=list(zip(*cols)), b_eq=rhs, bounds=(0, None), method='highs-ds')
    check(lp.success, lp.message)
    pts = [(c, rational(x)) for c, x in zip(cols, lp.x) if x > 0]
    check(all((w > 0 for c, w in pts)), 'primal sign')
    check(tuple((sum((w * c[i] for c, w in pts)) for i in range(len(rhs)))) == rhs, 'primal equations')
    radius = sum((w * best[c] for c, w in pts))
    dual = tuple(map(rational, lp.eqlin.marginals))
    check(dual[1] > 0 and dot(dual, rhs) == radius, 'dual contact or boundary')
    check(all((dot(dual, c) <= r for c, r in best.items())), 'dual inequality')
    return {
        'radius': str(radius),
        'safe': True,
        'columns': len(cols),
        'dual': list(map(str, dual)),
        'primal': [[str(w), best[c], *c[1:]] for c, w in pts]
    }


def radii(inp):
    data, Qs, worlds, inventory = inp
    return {
        'inventory': inventory,
        'radii': {name: {label(J): solve_radius(g, J) for J in Qs} for name, g in worlds.items()}
    }


def matrix(doc):
    worlds = [i for i in doc['radii'] if i != 'P']
    options = list(doc['radii']['P'])
    R = [[Q(doc['radii'][i][j]['radius']) for j in options] for i in worlds]
    return (worlds, options, [[max(row) / v for v in row] for row in R])


def optimise(M):
    """Solve the 6 x 16 game and certify both players with rational arithmetic."""
    n = len(M[0])
    lp = linprog(
        [0] * n + [1],
        A_ub=[[float(x) for x in r] + [-1] for r in M],
        b_ub=[0] * len(M),
        A_eq=[[1] * n + [0]],
        b_eq=[1],
        bounds=(0, None),
        method='highs-ds'
    )
    check(lp.success, lp.message)
    q = list(map(rational, lp.x[:-1]))
    p = [rational(-x) for x in lp.ineqlin.marginals]
    check(min(q + p) >= 0 and sum(q) == sum(p) == 1, 'simplex')
    high = max((dot(r, q) for r in M))
    low = min((dot(r, p) for r in zip(*M)))
    check(high == low, 'duality')
    return (q, p, high)


def report(doc):
    S, J, M = matrix(doc)
    q, p, V = optimise(M)

    def uniform(A):
        return [Q(int(j in A), len(A)) for j in J]
    pairs = [j for j in J if len(j) == 2]
    P = doc['radii']['P']
    score = {j: Q(P[j]['radius']) for j in pairs}
    ties = [j for j in pairs if score[j] == max(score.values())]
    pure = [max(col) for col in zip(*M)]
    qx = {'product_lex': uniform(ties[:1]), 'product_uniform': uniform(ties), 'optimal': q}

    def policy(q):
        loss = [dot(q, row) for row in M]
        return {
            'distribution': {j: str(x) for j, x in zip(J, q) if x},
            'losses': dict(zip(S, map(str, loss))),
            'worst': str(max(loss)),
            'after_draw': str(dot(q, pure)),
            'ratio_of_means': str(max((1 / dot(q, [1 / x for x in row]) for row in M)))
        }
    return {
        'scenarios': S,
        'options': J,
        'matrix': [list(map(str, r)) for r in M],
        'dual': dict(zip(S, map(str, p))),
        'value': str(V),
        'pure': str(min(pure)),
        'informed': {s: [j for j, v in zip(J, row) if v == 1] for s, row in zip(S, M)},
        'policies': {k: policy(v) for k, v in qx.items()}
    }


def materialise(doc):
    rep = report(doc)
    costs = [s['cost'] for s in json.loads((HERE / 'catalogue.json').read_text(encoding='utf-8'))['sensors']]
    txt = io.StringIO()
    out = csv.writer(txt, delimiter='\t', lineterminator='\n')
    out.writerow(['design'] + ['cost_' + str(i) for i in range(1, 6)] + ['cost', 'product'] + rep['scenarios'])
    for j in rep['options']:
        c = [v * int(str(i + 1) in j) for i, v in enumerate(costs)]
        out.writerow([j, *c, sum(c)] + [row[j]['radius'] for row in doc['radii'].values()])
    return {
        'radii.json': json.dumps(doc, indent=2) + '\n',
        'game.json': json.dumps(rep, indent=2) + '\n',
        'costs.tsv': txt.getvalue()
    }


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=Path, help='save a replication in a new directory')
    args = ap.parse_args()
    d = radii(build())
    out = materialise(d)
    if args.out:
        args.out.mkdir(exist_ok=False, parents=True)
        for k, t in out.items():
            (args.out / k).write_text(t, encoding='utf-8', newline='\n')
    else:
        for k, t in out.items():
            ref = (HERE / k).read_text(encoding='utf-8')
            if k == 'radii.json':
                ref = json.loads(ref)
                for s, row in ref['radii'].items():
                    for j, v in row.items():
                        key = lambda w: (w['radius'], w['safe'], w['columns'])
                        check(key(v) == key(d['radii'][s][j]), (s, j))
            else:
                check(t == ref, k)
    print('Exact primal-dual verification OK', d['inventory'], json.loads(out['game.json'])['value'])
