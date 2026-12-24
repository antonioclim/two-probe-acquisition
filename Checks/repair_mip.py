"""Independent mixed-integer check. Do not use any mass floors in the MIP.
Continuous probabilities on all purchases, a binary for each priced pair.
Solve directly with the raw radius ratios for each finite witness.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from repair_quota import fixed
from repair import cheapest


def oracle(h,g,b,a,s,w,prices,m):
    r=h+g
    vertices=list(range(1,r+b+1))
    cols=[()]+[(v,) for v in vertices]+list(combinations(vertices,2))
    fees=sorted(e for e in cols if prices.get(e,0)>0)
    size=len(cols)+len(fees)
    A=[]; bounds=[]
    for i in range(1,r+1):
        for j in range(r+1,r+b+1):
            for relaxed in range(1+int(i<=h)):
                best=1+(a-1)*s/(1+s) if relaxed else (1+a)/F(2)
                row=np.zeros(size)
                for ix,c in enumerate(cols):
                    radius=1
                    if c==(i,j):
                        radius=best
                    elif not relaxed and i<=h and len(c)==2 and c[0]==i and h<c[1]<=r:
                        radius=1+(a-1)*(1-s)/2
                    row[ix]=best/radius
                A.append(row)
                bounds.append(float(1+(a-1)*w))
    for j,e in enumerate(fees):
        row=np.zeros(size)
        row[cols.index(e)]=1
        row[len(cols)+j]=-1
        A.append(row)
        bounds.append(0.)
    E=[np.r_[np.ones(len(cols)),np.zeros(len(fees))]]
    rhs=[1.]
    if m is not None:
        E.append(np.r_[[int(len(c)==2 and c[0]<=h<c[1]<=r) for c in cols],
                       np.zeros(len(fees))])
        rhs.append(float(m))
    cost=np.r_[np.zeros(len(cols)),[float(prices[e]) for e in fees]]
    integrality=np.r_[np.zeros(len(cols)),np.ones(len(fees))]
    result=milp(cost,integrality=integrality,bounds=Bounds(0,1),
                constraints=[LinearConstraint(A,-np.inf,bounds),LinearConstraint(E,rhs,rhs)],
                options={'mip_rel_gap':0.0})
    if result.status==2:
        return None
    assert result.success, result.message
    v=result.x
    assert np.max(A@v-np.asarray(bounds))<1e-7
    assert np.max(abs(E@v-rhs))<1e-7
    assert np.min(v)>-1e-7 and np.max(v)<1+1e-7
    assert np.max(abs(integrality*(v-np.rint(v))))<1e-7
    assert abs(result.fun-round(result.fun))<1e-7
    return round(result.fun)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    calls=fail=0
    for h,g,b in [(1,1,2),(1,2,3),(2,2,3),(3,1,3),(4,2,2),(5,3,4)]:
        for a,s,w in [(2,F(4,5),F(4,9)),(3,F(4,5),F(4,9)),
                      (5,F(4,5),F(91,200)),(5,F(1,2),F(12,25)),
                      (5,F(4,5),F(48,109)),(3,F(9,10),F(47,100))]:
            for seed in range(4):
                prices={(i,j):(i*i+j*seed+i*j+3*seed)%7
                        for i,j in combinations(range(1,h+g+b+1),2)}
                if seed==0:
                    prices={}
                elif seed==1 and h==3:
                    prices={(1,5):4,(2,5):9,(3,5):3,(1,4):6,(2,4):10,(3,4):8}
                for m in [None,F(0),F(1,3),F(21,50),F(1,2),F(1)]:
                    args=h,g,b,a,s,w,prices
                    exact=cheapest(*args) if m is None else fixed(*args,m)
                    opt=oracle(*args,m)
                    assert (exact[0] if exact else None)==opt,(args,m,opt,exact)
                    calls+=1
                    fail+=int(opt is None)
    print('PASS  raw witness MIPs',calls,'feasible',calls-fail,'infeasible',fail)

