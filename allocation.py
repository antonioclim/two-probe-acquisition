"""Check the five-probe tables and all points in Fig. 1 with exact rational arithmetic."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import csv
import json

root = Path(__file__).resolve().parent
sensors = root / 'Verification' / 'sensors'
if not __debug__:
    raise SystemExit('Run with assertions enabled.')
options = ['-'] + list('12345') + [''.join(p) for p in combinations('12345', 2)]
cross = [a+b for a in '12' for b in '345']
one = F(1)
def read(name):
    return json.loads((sensors / name).read_text(encoding='utf-8'))

def ratios(raw):
    result = {}
    for model, row in raw.items():
        assert set(row) == set(options)
        radius = {k: F(v) for k,v in row.items()}
        best = max(radius.values())
        result[model] = {k: best/v for k,v in radius.items()}
    return result

def expected(game, q):
    assert set(q) <= set(options) and min(q.values()) >= 0 and sum(q.values()) == 1
    return {k: sum(q[p]*r[p] for p in q) for k,r in game.items()}

catalogue = read('catalogue.json')
assert catalogue['budget'] == 2 and catalogue['scale_factor'] == 3
assert [x['cost'] for x in catalogue['sensors']] == [1]*5
data = read('radii.json')['radii']
assert set(data) == set(cross) | {'P'}
assert all(v['safe'] for row in data.values() for v in row.values())
symmetric = ratios({k:{p:v['radius'] for p,v in row.items()} for k,row in data.items()})
assert set(symmetric.pop('P').values()) == {one}
assert all(max(expected(symmetric,{p:one}).values()) == 2 for p in options)
for pairs, target in [(options[-10:],F(19,10)),(cross,F(11,6))]:
    assert set(expected(symmetric,{p:F(1,len(pairs)) for p in pairs}).values()) == {target}
assert F(19,10)-F(11,6) == F(1,15) and F(1,15)/F(9,10) == F(2,27)
assert 2-F(11,6) == F(1,6)
assert F(2)/((2+5*one)/6) == F(12,7)
print('PASS  All fixed purchases, both uniform rules and the ratio of means')

raw = read('asymmetric.json')['radii']
assert set(raw) == set(cross) | {'13*'}
for model, row in raw.items():
    for purchase,v in row.items():
        if purchase == model.rstrip('*'):
            want = F(17,9) if model.endswith('*') else 2
        elif model in cross[:3] and purchase == '12':
            want = F(6,5)
        else:
            want = 1
        assert F(v) == want
asymmetric = ratios(raw)
print('PASS  All 112 entries for transfer factor three')

def weights(m):
    return {'12':m, **{p:F(1,6)-m/3 for p in cross[:3]}, **{p:F(1,6) for p in cross[3:]}}
with (root/'Figures'/'Figure_1.csv').open(encoding='ascii',newline='') as stream:
    rows = list(csv.reader(stream))[1:]
assert len(rows) == 25
for i, row in enumerate(rows):
    m = F(i,48)
    policy = weights(m)
    losses = {k:(v-1)/2 for k,v in expected(asymmetric, policy).items()}
    seventh = losses.pop('13*')
    assert set(losses.values()) == {F(5,12)}
    assert list(map(F,row)) == [m,policy['13'],policy['23'],F(5,12),seventh,max(seventh,F(5,12))]
    assert (seventh <= F(5,12)) == (i <= 15)
    if i == 16:
        assert seventh == F(34,81) and seventh-F(5,12) == F(1,324)
        assert 1+2*seventh-F(11,6) == F(1,162)
tickets = dict(zip(['12']+cross, [15,3,3,3,8,8,8], strict=True))
assert sum(tickets.values()) == 48
q = {p:F(v,48) for p,v in tickets.items()}
assert q == weights(F(5,16)) and set(expected(asymmetric,q).values()) == {F(11,6)}
inclusion = [sum(w for p,w in q.items() if z in p) for z in '12345']
assert inclusion == [F(1,2),F(13,16)]+[F(11,48)]*3
assert sum(inclusion) == 2 and sum(inclusion[2:]) == F(11,16)
print('PASS  Fig. 1, 25 rows against seven models, 48 tickets and all five marginals')

