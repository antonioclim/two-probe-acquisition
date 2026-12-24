"""Reconstruct the loss rows from (5), Section 6.1 and the relaxed permutations.

The six ordinary and three relaxed graphs share the same public projections.
For each graph, purchase and transfer factor we solve two linear programmes.
Two states must agree on every purchased coordinate. Other readings and all
mixing weights are independent across the states. No optimal radius, common
mixture, zero reading or symmetry of the two states is imposed.

Each state has five non-origin generator weights u_g and independent
scaled readings z_g = u_g y_g. The origin receives all unused weight. The
homogeneous box constraints imply z_g=0 when u_g=0. The increasing scale ray
requires a weighted scale at most r. The product generators allow every
signal in their intervals independently of the readings, so for feasibility
the positive state may use their upper endpoints and the negative state their
lower endpoints.

LP 1 minimises the common scale with w+ >= 1 and w- <= -1. LP 2 fixes this
minimum scale and maximises the simultaneous margin tau in w+ >= 1+tau and
w- <= -1-tau. The optimum margin must equal zero. Above that scale, a strict
conflict exists by mixing the two states separately towards (2a,0,+/-2) with
the same small positive weight. Nesting handles all larger scales.

The numerical solver only proposes primal and dual candidates. Every row,
multiplier sign, stationarity equation and objective identity is checked in
rational arithmetic. The stored sparse certificates can be checked without
a numerical solver. These tests cover the explicit graphs. The extension to
all completions uses the analytical argument.

Python 3.11+. Run 'python3 -B geometry_lp.py --certificates' for a standard
library check. Add NumPy and SciPy for '--check' to solve all LPs afresh.
'--generate DIRECTORY' writes results to a new directory. Without an option
the script solves the LPs and prints the JSON summary.
"""
from argparse import ArgumentParser
import csv
from fractions import Fraction as F
import gzip
from io import StringIO
from itertools import combinations
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SCALES = tuple(map(F, ('101/100', '11/10', '4/3', '10/7', '149/100', '3/2',
                       '151/100', '11/7', '2', '3', '17/3', '10', '100')))
OPTIONS = tuple(q for n in range(3) for q in combinations(range(1, 6), n))
TARGETS = ('13', '14', '15', '23', '24', '25', '13*', '14*', '15*')
LAST = 60  # 2 states x 5 blocks x (1 weight + 5 scaled readings)
N = LAST + 1
C = [0]*LAST + [1]
SUMMARY = 'geometry_lp.json'
TABLE = 'geometry_lp.csv'
CERTS = 'geometry_certificates.json.gz'


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def constraints(a, model, observed, radius=None):
    """Sparse rows of A x <= b and E x = 0, with all variables free."""
    upper, equal = [], []
    i, j = int(model[0]), int(model[1])
    v = {1: F(1), 2: (a+1)/(a+2), 3: F(0), 4: F(0), 5: F(0)}
    t = v[2] if model.endswith('*') else v[i]
    for state, sign in enumerate((1, -1)):
        indices = [30*state+6*g for g in range(5)]
        upper.append(({k: 1 for k in indices}, 1))
        costs = dict(zip(indices, (1, 1, 1, a, 2*a), strict=True))
        # Minus sign times the attainable signal of this state.
        signals = dict(zip(indices, (-sign, sign, 0, -1, -2), strict=True))
        if radius is None:
            costs[LAST] = -1                   # LAST is the scale
            upper.append((costs, 0))
        else:
            signals[LAST] = -1                 # LAST is minus the margin
            upper.append((costs, radius))
        upper.append((signals, -1))
        for g, k in enumerate(indices):
            upper.append(({k: -1}, 0))
            for h in range(1, 6):
                for b in (-1, 1):
                    upper.append(({k+h: b, k: -2}, 0))
            for h in (1, 2):
                for p in (3, 4, 5):
                    for b in (-1, 1):
                        upper.append(({k+h: b, k+p: -b, k: -v[h]}, 0))
            if g in (0, 1):
                orient = 1 if g == 0 else -1
                for h in range(1, 6):
                    for b in (-1, 1):
                        upper.append(({k+h: b, k: -1-b*orient*v[h]}, 0))
                upper.append(({k+i: -orient, k+j: orient, k: t}, 0))
    for h in observed:
        equal.append(({30*state+6*g+h: sign
                       for state, sign in enumerate((1, -1)) for g in range(5)}, 0))
    return upper, equal


def arrays(rows):
    import numpy as np
    if not rows:
        return None, None
    matrix = np.zeros((len(rows), N))
    rhs = np.zeros(len(rows))
    for r, (coeff, bound) in enumerate(rows):
        for j, value in coeff.items():
            matrix[r, j] = float(value)
        rhs[r] = float(bound)
    return matrix, rhs


def rational(values):
    # The denominator cap is only a search heuristic. No tolerance is used to
    # accept any certificate, including a candidate with a rounded zero entry.
    return [F(float(x)).limit_denominator(10**6) if x else 0 for x in values]


def recover_dual(rows, hint):
    """Solve exact stationarity on the non-zero support of a proposed dual."""
    equations = [{} for _ in C]
    for j, ((row, _), v) in enumerate(zip(rows, hint, strict=True)):
        if v:
            for i, t in row.items():
                if t:
                    equations[i][j] = F(t)
    pivots = {}
    for equation, rhs in zip(equations, C, strict=True):
        target = F(rhs)
        while equation:
            j = min(equation)
            h = equation.pop(j)
            if j not in pivots:
                pivots[j] = ({k: t/h for k, t in equation.items()}, target/h)
                break
            earlier, value = pivots[j]
            target -= h*value
            for k, t in earlier.items():
                equation[k] = equation.get(k, 0) - h*t
                if not equation[k]:
                    del equation[k]
        else:
            require(target == 0, 'inconsistent dual support')
    multipliers = rational(hint)
    for j in sorted(pivots, reverse=True):
        row, target = pivots[j]
        multipliers[j] = target - sum(v*multipliers[k] for k, v in row.items())
    return multipliers


def propose(upper, equal):
    from scipy.optimize import linprog
    result = linprog(C, *arrays(upper), *arrays(equal), bounds=(None, None),
                     method='highs-ds')
    require(result.success, result.message)
    x = rational(result.x)
    hint = list(result.ineqlin.marginals) + list(result.eqlin.marginals)
    dual = rational(hint)
    candidate = [0]*N
    rows = upper+equal
    for (row, _), weight in zip(rows, dual, strict=True):
        if weight:
            for k, value in row.items():
                candidate[k] += value*weight
    if candidate != C:
        dual = recover_dual(rows, hint)
    return x, dual


def verify(upper, equal, x, dual):
    """A valid primal-dual pair establishes an exact LP optimum."""
    require(len(x) == N and len(dual) == len(upper)+len(equal), 'dimension')
    require(all(v <= 0 for v in dual[:len(upper)]), 'dual sign')
    stationarity = [0]*N
    value = F(0)
    for j, ((row, rhs), weight) in enumerate(zip(upper+equal, dual, strict=True)):
        lhs = sum(t*x[k] for k, t in row.items() if x[k])
        require(lhs == rhs if j >= len(upper) else lhs <= rhs, 'primal feasibility')
        if weight:
            value += weight*rhs
            for k, t in row.items():
                stationarity[k] += t*weight
    require(stationarity == C, 'dual stationarity')
    require(value == x[LAST], 'non-zero duality gap')
    return value


def sparse(values):
    return [[i, str(v)] for i, v in enumerate(values) if v]


def restore(pairs, n):
    values = [0]*n
    for i, v in pairs:
        require(type(i) is int and 0 <= i < n and not values[i], 'sparse index')
        values[i] = F(v)
        require(values[i] != 0, 'stored zero')
    return values


def prediction(a, model, q):
    """The analytical comparison follows both LP checks."""
    if q == (int(model[0]), int(model[1])):
        return 1+(a-1)*(a+1)/(2*a+3) if model.endswith('*') else (1+a)/2
    if q == (1, 2) and model.startswith('1') and not model.endswith('*'):
        return 1+(a-1)/(2*(a+2))
    return F(1)


def audit(stored=None, save=None):
    labels = [''.join(map(str, q)) or '-' for q in OPTIONS]
    radii = {}
    count = 0
    table = StringIO()
    writer = csv.writer(table, lineterminator='\n')
    writer.writerow(['a', 'model', 'purchase', 'radius', 'maximum_margin', 'normalised_loss'])
    for a in SCALES:
        rows = {}
        for model in TARGETS:
            row = []
            for q, label in zip(OPTIONS, labels, strict=True):
                key = '/'.join((str(a), model, label))
                result = []
                record = []
                for part in (0, 1):
                    upper, equal = constraints(a, model, q, result[0] if part else None)
                    if stored is None:
                        x, dual = propose(upper, equal)
                    else:
                        require(key in stored and len(stored[key]) == 2, key)
                        sx, sy = stored[key][part]
                        x = restore(sx, N)
                        dual = restore(sy, len(upper)+len(equal))
                    result.append(verify(upper, equal, x, dual))
                    if save is not None:
                        record.append([sparse(x), sparse(dual)])
                if save is not None:
                    save[key] = record
                r, minus_margin = result
                require(minus_margin == 0 and 1 <= r < 2*a, (key, 'endpoint'))
                require(r == prediction(a, model, q), (key, 'radius'))
                row.append(r)
                count += 1
            rows[model] = list(map(str, row))
            best = max(row)
            for label, r in zip(labels, row, strict=True):
                writer.writerow([a, model, label, r, 0, (best/r-1)/(a-1)])
        radii[str(a)] = rows
    if stored is not None:
        require(len(stored) == count, 'number of certificate pairs')
    require(count == 1872, 'coverage')
    report = {'purchases': labels, 'radii_by_dilation': radii, 'safe_endpoints': count,
              'exact_primal_dual_checks': 2*count, 'variables_per_lp': N,
              'weak_conflict_inequalities': len(constraints(F(3), '13', ())[0]),
              'observation_equalities': 'one per purchased coordinate',
              'maximum_simultaneous_margin_at_each_threshold': '0'}
    return report, table.getvalue()


def main():
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--check', action='store_true', help='re-solve all 3744 LPs')
    mode.add_argument('--certificates', action='store_true', help='check the stored witnesses')
    mode.add_argument('--generate', type=Path, help='generate evidence in a new directory')
    args = parser.parse_args()
    saved = {} if args.generate else None
    stored = None
    if args.certificates:
        with gzip.open(ROOT/CERTS, 'rt', encoding='utf-8') as fp:
            stored = json.load(fp)
    report, table = audit(stored, saved)
    if args.check or args.certificates:
        expected = json.loads((ROOT/SUMMARY).read_text(encoding='utf-8'))
        require(report == expected, 'geometry LP report mismatch')
        require(table == (ROOT/TABLE).read_text(encoding='utf-8'), 'geometry CSV mismatch')
    elif args.generate:
        args.generate.mkdir(parents=True, exist_ok=False)
        (args.generate/SUMMARY).write_bytes((json.dumps(report, indent=2)+'\n').encode())
        (args.generate/TABLE).write_bytes(table.encode())
        payload = json.dumps(saved, separators=(',', ':')).encode()
        (args.generate/CERTS).write_bytes(gzip.compress(payload, mtime=0))
    else:
        print(json.dumps(report, indent=2))
        return
    print('PASS ', 'stored witnesses' if args.certificates else 'fresh LP solutions',
          report['safe_endpoints'], 'safe thresholds,', report['exact_primal_dual_checks'],
          'rational primal-dual checks')


if __name__ == '__main__':
    main()
