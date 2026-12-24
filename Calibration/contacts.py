"""Exact axis witnesses and exposed sections for the augmented profile in S5.4.

The JSON holds 1-based specimen indices for - and + on each successive
axis. The default verification has no solver dependency. --search runs an
optional independent floating-point search then checks exact weights.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product, combinations
import json, sys

base = Path(__file__).resolve().parent
raw = [list(map(Q, line.split(',')[1:])) for line in
       (base/'wine.data').read_text().splitlines() if line.strip()]
assert len(raw)==178 and all(len(row)==13 for row in raw)
cols = [[(x-sum(c)/178)/(max(c)-min(c)) for x in c] for c in zip(*raw)]
A = [[Q(1)]*178]+cols
indices = range(13)
d = Q(1,500)
t = 1+4*d
seeds = json.loads((base/'axes.json').read_text())
assert len(seeds)==26
zero = (Q(0),)*13

def axis(i, scale):
    return tuple(scale*(i==k) for k in indices)

def solve(seed, rhs):
    assert len(seed)==len(set(seed))==14 and min(seed)>0 and max(seed)<=178
    M = [[r[j-1] for j in seed]+[b] for r,b in zip(A,rhs)]
    for i in range(14):
        k=next(k for k in range(i,14) if M[k][i])
        M[i],M[k]=M[k],M[i]
        M[i]=[x/M[i][i] for x in M[i]]
        for k,r in enumerate(M):
            if k!=i:
                M[k]=[x-r[i]*y for x,y in zip(r,M[i])]
    w=[r[-1] for r in M]
    assert min(w)>=0 and sum(w)==1
    assert [sum(x*r[j-1] for j,x in zip(seed,w)) for r in A]==rhs
    return min(w)

axes={zero}
for k,(i,s) in enumerate(product(indices,(-1,1))):
    b=[Q(1),*axis(i,s*Q(2,25))]
    solve(seeds[k],b)
    if '--search' in sys.argv:
        from scipy.optimize import linprog
        import numpy as np
        sol=linprog(np.zeros(178),A_eq=np.array(A,float),b_eq=np.array(b,float),method='highs-ds')
        assert sol.success
        solve([int(j)+1 for j in np.flatnonzero(sol.x>0)],b)
    axes.add(axis(i,s*4*d))
print('PASS  26 rational axis certificates, 14 weights each')
# E0 contains these signed axis endpoints. Midpoints also belong to E0.
mid={tuple((x+y)/2 for x,y in zip(a,b)) for a,b in product(axes,repeat=2)}
# Non-face generators, using infinity bounds on y and absolute w.
assert all(abs(x)<=1 for row in cols for x in row)
for r,y,w in [(0,0,0),(1,Q(1,10),0),(t,0,1),(10,0,2),
              (10,1,1),(10,Q(1,10),1),(100,1,2)]:
    assert y<=d+Q(r-w,4) and w<=min(r,1+Q(r-1,9),2)
    assert t*w+8*y<=r
count=0
for i,j in combinations(indices,2):
    # At unit scale delta*T is inside the cube verified in cube.py.
    for zsum in (1,2):
        assert abs(t-4*d*zsum)<=1
    face={zero}
    face.update(axis(k,2*d) for k in indices)
    face.update(axis(k,-2*d) for k in indices if k not in (i,j))
    face.update(tuple(a+b for a,b in zip(axis(i,s*2*d),axis(j,-s*2*d))) for s in (-1,1))
    assert len(face)==27 and face<=mid
    for s in (-1,1):
        for y in face:
            assert abs(t*s-4*s*(y[i]+y[j]))<=t
            assert max(map(abs,y))<=d+(t-1)/4
            count+=1
        for c in zip(*face):
            assert min(c)==-2*d and max(c)==2*d
assert count==4212 and d+(t-1)/4==2*d
assert 10*t<100 and 1+(t-1)/9<2
print('PASS  4212 signed face generators, 78 targets, both signs and 13 common sections')
for n in (12,13):
    N=n*(n-1)//2
    uniform=t-(t-1)/N
    assert uniform=={12:Q(1663,1650),13:Q(9827,9750)}[n]
    print('PASS  augmented profile',N,'pairs, uniform',uniform,'withdrawal gap',t-uniform)
