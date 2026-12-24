"""Alternative exact Wine audit by upper envelopes of lines (standard library).

Place beside wine.data and pairs.csv. The readings alone determine all
coefficients. The CSV is consulted only for a final equality test.
Keep the stress factor at ten. Widening the contracted outer envelope about
its centre by lambda >= 1 leaves the stress-scale reference points fixed.
"""
from csv import DictReader, reader
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).parent
IDS = tuple(range(1,14))
MODES = ('nominal','box','omit','both')


def upper(rows):
    # Max of intercept + slope*t on the whole real axis, tracking row labels.
    stack = []
    for m,b,k in sorted(rows):
        if stack and stack[-1][0] == m:
            stack.pop()
        while stack:
            n,a,_,start = stack[-1]
            t = F(a-b,m-n)
            if start is None or t > start:
                break
            stack.pop()
        stack.append((m,b,k,t if stack else None))
    return stack


def knots(rows, delete):
    # Deleting a row never attaining the maximum on an open interval
    # cannot change the upper envelope by continuity.
    top = upper(rows)
    yield from (start for *_,start in top[1:])
    if delete:
        for _,_,excluded,_ in top:
            alt = upper(r for r in rows if r[2] != excluded)
            yield from (start for *_,start in alt[1:])


def coeffs(data,i,j,label):
    points = [(row[i],row[j]) for row in data]
    pos = [k for k,row in enumerate(data) if row[0]==label]
    neg = [k for k,row in enumerate(data) if row[0]!=label]
    rays = {(0,1),(0,-1)}
    for side in (-1,1):
        vv = [(y,side*x,k) for k,(x,y) in enumerate(points)]
        vv_neg = [(-y,-x,k) for y,x,k in vv]
        tt = {F(0)}
        for rr in (vv,vv_neg):
            tt.update(knots(rr,False))
        tt.update(knots([vv[k] for k in pos],True))
        tt.update(knots([vv_neg[k] for k in neg],True))
        rays.update((side*t.denominator,t.numerator) for t in tt)
    out = [F(2)]*4
    dx,dy = (max(col)-min(col) for col in zip(*points))
    for u,v in rays:
        s = [u*x+v*y for x,y in points]
        w = max(s)-min(s)
        a,b = sorted((s[k] for k in pos),reverse=True)[:2]
        c,d = sorted(s[k] for k in neg)[:2]
        old = a-c
        new = min(a-d,b-c)
        for k,r in enumerate((old,old,new,new)):
            err = (abs(u)*dx+abs(v)*dy)*(k%2)
            out[k] = min(out[k],F(50*r-err,50*w+err))
    return dict(zip(MODES,out)),len(rays)


def check():
    data = []
    with (HERE/'wine.data').open() as fp:
        for c,*xx in reader(fp):
            raw = [F(v)*10**6 for v in xx]
            assert len(raw) == 13 and all(z.denominator==1 for z in raw)
            data.append([int(c),*map(int,raw)])
    assert len(data)==178
    pairs = tuple(combinations(IDS,2))
    got = {}
    count = 0
    for i,j in pairs:
        for label in (1,2,3):
            values,n = coeffs(data,i,j,label)
            count += n
            got.update({(label,i,j,m):v for m,v in values.items()})
    with (HERE/'pairs.csv').open() as fp:
        expected = {(int(r['class']),int(r['i']),int(r['j']),r['mode']):F(r['coefficient'])
                    for r in DictReader(fp)}
    assert got==expected and len(got)==936
    print('PASS  independently regenerated',len(got),'Wine coefficients on',count,'rays')
    scales = [F(1),F(101,100),F(6,5),F(3,2),F(2)]
    targets = []
    for mode in MODES:
        q = {(i,j):10*min(got[k,i,j,mode] for k in (1,2,3)) for i,j in pairs}
        panels = {p:min(q[ij] for ij in combinations(p,2))
                  for n in range(2,14) for p in combinations(IDS,n)}
        assert len(panels)==8178
        print(mode,'largest common size and count by nominal width multiplier')
        row = []
        for factor in scales:
            accepted = [p for p,x in panels.items() if x>=factor]
            n = max(map(len,accepted))
            print(str(factor),n,sum(len(p)==n for p in accepted))
            row.append(n)
        targets.append(row)
        if mode=='nominal':
            assert max(v for p,v in panels.items() if len(p)==12)==F(1295,1289)
            assert max(v for p,v in panels.items() if len(p)==11)==F(10910,10439)
    assert [r[0] for r in targets]==[12,10,9,8]
    assert targets[0][1]==11
    print('PASS  nominal 12-assay width limit 1295/1289, 11-assay limit 10910/10439')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
