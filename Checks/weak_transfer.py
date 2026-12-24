"""One-scale witness check for symmetric hulls augmented by (3a,0,+/-3).

The active equalities in both the C and D polytopes are coordinate bounds
or integer differences. At a vertex each connected component of the active
differences has an active coordinate bound (otherwise translation of that
component in both directions is feasible). Hence the vertices are integral.
This test deliberately includes each integer point, not just vertices.
"""
from itertools import product,combinations
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog

TOL=1e-8

def solve(c,A,b,E,f):
    out=linprog(c,A_ub=A,b_ub=b,A_eq=E,b_eq=f,method='highs')
    if not out.success:raise ArithmeticError(out.message)
    err=max(-np.min(out.x),-np.min(out.slack),np.max(abs(out.con)),
            np.max(A.T@out.ineqlin.marginals+E.T@out.eqlin.marginals-c),
            np.max(out.ineqlin.marginals),
            abs(out.fun-b@out.ineqlin.marginals-f@out.eqlin.marginals))
    if err>TOL:raise ArithmeticError(err)
    return out.fun

def check(n,aa):
    a=float(aa)
    h=n//2
    cross=list(product(range(h),range(h,n)))
    C=[y for y in product(range(-2,3),repeat=n) if
       all(abs(y[i]-y[j])<=1 for i,j in cross)]
    v=tuple(int(i<h) for i in range(n))
    count=0
    for target in cross:
        i,j=target
        D=[y for y in C if y[i]-y[j]==1 and all(abs(t-u)<=1 for t,u in zip(y,v))]
        nodes=[(0,(0,)*n,0)]+[(1,y,1) for y in D]+[(1,tuple(-u for u in y),-1) for y in D]
        nodes += [(t,y,w) for y in C for t,w in ((1,0),(a,1),(a,-1),(2*a,2),(2*a,-2))]
        nodes += [(3*a,(0,)*n,w) for w in (-3,3)]
        if any(any(y) and w==3 for t,y,w in nodes):raise ArithmeticError('product obstruction')
        # The two signed states have separate convex weights. Last variable is common scale.
        t=np.array([p[0] for p in nodes])
        y=np.array([p[1] for p in nodes]).T
        w=np.array([p[2] for p in nodes])
        z=np.zeros_like(w)
        o=np.ones_like(w)
        obj=np.r_[z,z,1]
        A=np.array([np.r_[t,z,-1],np.r_[z,t,-1],np.r_[-w,z,0],np.r_[z,w,0]])
        b=np.array([0.,0.,-1.,-1.])
        total=np.array([np.r_[o,z,0],np.r_[z,o,0]])
        diff=np.hstack((y,-y,np.zeros((n,1))))
        E=np.vstack((total,diff))
        # Central symmetry of C gives (C-C)/2=C.
        # Minimise the common scale for each prescribed weak half-difference.
        cuts=[solve(obj,A,b,E,np.r_[1,1,2*np.array(u)]) for u in C]
        if abs(max(cuts)-a)>TOL:raise ArithmeticError(('failed weak transfer',target,max(cuts)))
        count+=len(cuts)
        for k in range(3):
            for Q in combinations(range(n),k):
                E=np.vstack((total,diff[list(Q)]))
                scale=solve(obj,A,b,E,np.r_[1.,1.,np.zeros(k)])
                expected=(1+a)/2 if Q==target else 1.
                if abs(scale-expected)>TOL:raise ArithmeticError((target,Q,scale,expected))
                count+=1
        # Interpolation with the appended generators at zero makes the threshold
        # signals strict arbitrarily close above the returned contact scale.
    print(f'PASS  n={n}  a={aa}  models={len(cross)}  integer readings={len(C)}  LPs={count}',flush=True)
    return count

if __name__=='__main__':
    count=sum(check(n,a) for n,a in ((4,F(3,2)),(5,F(3)),(6,F(5))))
    print(f'PASS  {count} LPs with primal and dual checks at tolerance {TOL:g}')
