"""Column slacks, the affine constraints and the extra model in Online Resource 1, Section G4 and in the paper, Section 6."""
from fractions import Fraction as F
import csv
import json
from pathlib import Path

HERE = Path(__file__).parent
CROSS = '13 14 15 23 24 25'.split()
INSIDE = '12 34 35 45'.split()
SMALL = list('-12345')
ALL = SMALL + CROSS + INSIDE
OPT = F(5, 12)


def check(radii, extra):
    assert set(radii) == set(CROSS + (['13*'] if extra else []))
    assert all(set(r) == set(ALL) for r in radii.values())
    loss = {l: {e: (max(r.values()) / R - 1)/2 for e, R in r.items()}
            for l, r in radii.items()}
    B = {l: {e: 1 - 2*loss[l][e] for e in ALL} for l in CROSS}
    slack = {e: 1 - sum(B[l][e] for l in CROSS) for e in ALL}
    for l in CROSS:
        assert all(B[l][e] == (l == e) for e in CROSS)
        assert all(B[l][e] == 0 for e in SMALL)
        assert radii[l][l] + radii[l]['-'] > sum(radii[l][k] for k in l)
    for e in ALL:
        assert slack[e] == (0 if e in CROSS or (extra and e == '12') else 1)
        # Affine aggregate identity on all 16 vertices of the lottery simplex.
        assert sum(loss[l][e] - OPT for l in CROSS) == slack[e]/2
        assert slack[e] <= 12 * (max(row[e] for row in loss.values()) - OPT)
    good = []
    for i in range(25):
        m = F(i, 48)
        x = dict.fromkeys(ALL, F(0))
        x['12'] = m
        for l in CROSS:
            x[l] = F(1, 6) - sum(B[l][e] * x[e] for e in INSIDE)
        if not extra:
            assert sum(x.values()) == 1 + m
            if m:
                continue
        assert sum(x.values()) == 1 and min(x.values()) >= 0
        values = {l: sum(x[e] * row[e] for e in ALL) for l, row in loss.items()}
        assert all(values[l] == OPT for l in CROSS)
        if max(values.values()) == OPT:
            good.append(m)
        if i == 16:
            assert values['13*'] == F(34, 81)
    assert good == [F(i, 48) for i in range(16 if extra else 1)]
    return dict(internal_slack={e: slack[e] for e in INSIDE},
                vertices=len(ALL), grid_optima=len(good), last=max(good))


if __name__ == '__main__':
    with (HERE/'costs.tsv').open(encoding='ascii') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    sym = {l: {r['design']: F(r[l]) for r in rows} for l in CROSS}
    data = json.loads((HERE/'asymmetric.json').read_text(encoding='utf-8'))
    assert data['a'] == 3
    asym = {l: {e: F(x) for e, x in r.items()} for l, r in data['radii'].items()}
    print(json.dumps(dict(symmetric=check(sym, False), asymmetric=check(asym, True)),
                     default=str, indent=2, sort_keys=True))
