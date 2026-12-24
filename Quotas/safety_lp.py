"""Finite tests of implementation safety under a fixed joint-purchase quota.

Pass the path to Quotas/geometry_lp.json as first argument. The assumed
opponent changes the probabilities before model selection and before the
private draw. All admissible post-change policies keep the quota exactly.
"""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog

TOL=1e-9
def require(cond,where):
    if not cond: raise ArithmeticError(where)

def solve(c,A,b,E,f):
    """Primal and dual checks for min c'x, Ax <= b, Ex = f, x >= 0."""
    result = linprog(c,A,b,E,f,bounds=(0,None),method='highs-ds',
                      options={'dual_feasibility_tolerance':1e-10,
                               'primal_feasibility_tolerance':1e-10})
    require(result.success,result.message)
    x=result.x
    y,z=result.ineqlin.marginals,result.eqlin.marginals
    err=max(-x.min(),(A@x-b).max(),abs(E@x-f).max(),y.max(),
            (A.T@y+E.T@z-c).max(),abs(c@x-b@y-f@z))
    require(err<=TOL,'duality')
    return x

def verify(data):
    names=data['purchases']
    frozen=names.index('12')
    n=len(names)
    E=np.array([[1.]*n,[float(i==frozen) for i in range(n)]])
    counter={6:0,3:0,0:0}
    attacks=0
    variants=0
    for dilation,rad in data['radii_by_dilation'].items():
        a=F(dilation)
        lam=(a+1)/(2*a+3)
        rows=[]
        for item in rad.values():
            rr=list(map(F,item))
            rows.append([(max(rr)/y-1)/(a-1) for y in rr])
        L=np.asarray(rows,dtype=float)
        slopes=[]
        for x in rows:
            free=[v for i,v in enumerate(x) if i!=frozen]
            # In each row a transfer from its unique target to any other
            # free coordinate gains exactly the range, up to exhaustion.
            require(free.count(0)==1 and len(set(free))==2,'row structure')
            slopes.append(max(free))
        m0=min(F(1,2),F(5,4)/(a+1))
        b=max(F(1,2),2*a/(2*a+3))
        quotas={F(0),F(1,4),m0,(m0+b)/2,b,(b+1)/2,F(1),3/(2*a+3)}
        if a==3: quotas.update([F(1,3),F(47,150)])
        for m in sorted(quotas):
            f=np.array([1.,float(m)])
            E17=np.column_stack((E,np.zeros(2)))
            c=np.eye(n+1)[-1]
            # Compute the nominal policy from the game matrix.
            nom=solve(c,np.column_stack((L,-np.ones(len(rows)))),np.zeros(len(rows)),E17,f)
            variants+=1
            W=max(F(5,12),(2+m)/6,(a+1)*(5+m)/(3*(4*a+5)))
            require(abs(nom[-1]-float(W))<=TOL,'nominal value')
            ceilings={W,(W+F(1,2))/2,F(1,2),F(11,20),lam,F(1,2)-m/6,
                      m*(a+1)/3,F(21,50)}
            for w in sorted(h for h in ceilings if W<=h<=F(11,20)):
                v=max(F(0),1-2*w)
                u=max(F(0),1-w/lam,1-2*w-m/3)
                k=3*((v>0)+(u>0))
                counter[k]+=1
                D=1-m-3*(v+u)
                r=D/k if k else 1-m
                # A row unable to break the ceiling even after depletion
                # of its target imposes no safety condition. All others
                # require room for the full adverse transfer at the row's
                # own range. Use exact arithmetic to identify ties.
                keep=[i for i,t in enumerate(rows)
                      if t[frozen]*m+slopes[i]*(1-m)>w]
                require(bool(keep)==bool(k),'redundancy and saturation')
                if keep:
                    A=np.column_stack((L[keep],[float(slopes[i]) for i in keep]))
                    centre=solve(-c,A,np.full(len(keep),float(w)),E17,f)
                    expect=np.array([float(m if name=='12' else
                                v+r if name in ('23','24','25') else
                                u+r if u and name in ('13','14','15') else 0)
                                for name in names]+[float(r)])
                    require(abs(centre-expect).max()<=TOL,'robust centre')
                else:
                    centre=np.r_[nom[:-1],float(r)]
                if a!=3 and not (k and w==W):continue
                if a!=3 and m!=0:continue
                # Independent attacks maximise each row over a full TV
                # ball. Non-negative auxiliaries bound positive increments
                # whose sum equals TV at the smallest admissible choice.
                B=np.vstack((np.column_stack((np.eye(n),-np.eye(n))),
                             np.r_[np.zeros(n),np.ones(n)]))
                E2=np.column_stack((E,np.zeros_like(E)))
                for design,rad0 in ((nom,min(1-m,2*(w-W)) if k else 1-m),
                                    (centre,r)):
                    for radius in {rad0,min(1-m,rad0+F(1,100000))}:
                        top=0
                        for loss in L:
                            alt=solve(np.r_[-loss,np.zeros(n)],B,
                                       np.r_[design[:-1],float(radius)],E2,f)
                            top=max(top,loss@alt[:n])
                            attacks+=1
                        if design is nom:
                            require(abs(top-float(min(F(1,2),W+radius/2)))<=TOL,'envelope')
                        if radius<=rad0:
                            require(top<=float(w)+TOL,'safety')
                        else:
                            require(top>float(w)+TOL,'sharpness')
    print('PASS  Nominal LPs',variants,'quota/ceiling cases by positive floors',counter)
    print('PASS  Centre LPs',counter[3]+counter[6],'whole-slice cases',counter[0],
          'individual adverse LPs',attacks,'total',variants+counter[3]+counter[6]+attacks)
if __name__=='__main__':
    verify(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8")))
