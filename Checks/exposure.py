"""Test D10 directly by maximising each row's margin against all other rows."""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from deformation_lp import model, require, TOL

def check(h,g,b,a,L):
    q,Y,_=model(h,g,b,a,L)
    n=len(q)
    k=(1+a)/(L+1+a)
    C=g*b+1/k+(h-1)*min(b,1/k)
    pred=(h+g)*b+h*b*(L+1>C)
    wins=0
    for i, row in enumerate(Y):
        others=np.delete(Y,i,axis=0)
        A=np.column_stack([others-row,np.ones(len(others))])
        E=np.array([[1.0]*n+[0.0]])
        c=np.array([0.0]*n+[-1.0])
        sol=linprog(c,A,np.zeros(len(others)),E,[1.],
                    bounds=[(0,None)]*n+[(None,None)],method='highs-ds')
        require(sol.success,'max margin')
        x,y,z=sol.x,sol.ineqlin.marginals,sol.eqlin.marginals
        rc=c-y@A-z@E
        gap=max(abs(c@x-z[0]),np.max(A@x),abs((E@x)[0]-1),
                -min(x[:-1]),max(y),-min(rc[:-1]),abs(rc[-1]))
        require(gap<TOL,'primal/dual check')
        wins+=int(x[-1]>TOL)
        # Ordinary rows have an entry of 1/2, relaxed rows have none.
        require((x[-1]>TOL)==(max(row)==0.5 or L+1>C),'row',i,h,g,b,a,L)
    require(wins==pred,'minimum size',wins,pred)
    print(f'PASS  h={h} g={g} b={b} a={a} L={L} C1={C} exposed={wins}/{len(Y)}')
    return len(Y)

if __name__=='__main__':
    total=0
    for h,g,b in [(1,1,3),(1,2,3),(2,1,3),(2,2,2),(3,2,3),(2,3,4)]:
        for a,L in [(2,2),(2,8),(3,8),(5,8),(5,12),(2,40)]:
            total+=check(h,g,b,F(a),F(L))
    for a in [F(7,5),F(3,2),F(8,5)]:
        total+=check(1,1,3,a,2*(a+1))
    print('PASS  row-exposure LPs',total, 'in 39 games')

