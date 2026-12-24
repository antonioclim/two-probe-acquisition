"""Safety of a two-action decision over the convex hull of supplied vertices.
The last coordinate is the utility difference. Preceding coordinates are
the readings already selected. Do not treat a sample as an outer hull.
A numerical solve proposes a score or conflict. Only rational rechecks
can certify one. Otherwise the routine raises an exception.
"""
from fractions import Fraction as F
import random
from scipy.optimize import linprog

def fr(x):
    if type(x) not in (int,str,F):raise TypeError('Use integers, rational strings or fractions')
    return F(x)

def dot(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))

def verify(rows,epsilon,a,p,c):
    a,c,e=fr(a),fr(c),fr(epsilon)
    rows=list(rows)
    p=list(map(fr,p))
    if e<=0 or not 0<a<1 or not rows:return False
    for row in rows:
        *ys,g=map(fr,row)
        if len(ys)!=len(p):return False
        if not a*(g-e)<=dot(p,ys)+c<=(1-a)*(g+e):return False
    return True

def reconstruct(x):
    return [F(float(z)).limit_denominator(10**6) for z in x]

def tighten(A,B,x):
    """Solve candidate tight rows over Q, using the LP only to order rows.
    The caller must still verify every original inequality.
    """
    base = {}
    q = reconstruct(x)
    for i in sorted(range(len(B)),key=lambda i: abs(float(dot(A[i],x)-B[i]))):
        row = list(map(fr, A[i])) + [fr(B[i])]
        for j,r in base.items():
            row = [a-row[j]*b for a,b in zip(row,r)]
        pivot = next((j for j,a in enumerate(row[:-1]) if a), None)
        if pivot is None: continue
        row = [a/row[pivot] for a in row]
        for j,r in base.items():
            base[j] = [a-r[pivot]*b for a,b in zip(r,row)]
        base[pivot] = row
        for j,r in base.items():
            q[j] = r[-1]-sum(a*b for k,(a,b) in enumerate(zip(r,q)) if k!=j)
        yield q[:]
        if len(base)==len(q): return


def decide(rows,epsilon):
    if not __debug__:raise RuntimeError('Assertions required')
    rows=[list(map(fr,row)) for row in rows]
    e=fr(epsilon)
    if e<=0 or not rows or len(rows[0]) not in (1,2,3) or len(set(map(len,rows)))!=1:
        raise ValueError('Provide nonempty vertex list, at most two readings and positive tolerance')
    d=len(rows[0])-1
    if max(row[-1] for row in rows)<=e:return ('constant',2)
    if min(row[-1] for row in rows)>=-e:return ('constant',1)
    A=[];B=[]
    for *y,g in rows:
        A.extend([[g-e,*[-z for z in y],-1],[g+e,*y,1]])
        B.extend([0,g+e])
    sol=linprog([0]*(d+2),A_ub=A,b_ub=B,bounds=[(0,1)]+[(None,None)]*(d+1),method='highs')
    if sol.success:
        a,*p,c=reconstruct(sol.x)
        if verify(rows,e,a,p,c):return ('score',a,tuple(p),c)
        for a,*p,c in tighten(A,B,sol.x):
            if verify(rows,e,a,p,c):return ('score',a,tuple(p),c)
    # Construct two rational convex combinations with identical readings.
    n=len(rows)
    g=[row[-1] for row in rows]
    eq=[[1]*n+[0]*(n+1),[0]*n+[1]*n+[0]]
    for j in range(d):
        y=[row[j] for row in rows]
        eq.append(y+[-z for z in y]+[0])
    sol=linprog([0]*(2*n)+[-1],A_ub=[[-x for x in g]+[0]*n+[1],[0]*n+g+[1]],
        b_ub=[0,0],A_eq=eq,b_eq=[1,1]+[0]*d,bounds=[(0,None)]*(2*n)+[(None,None)],method='highs')
    if sol.success:
        x=reconstruct(sol.x)
        s,t=x[:n],x[n:2*n]
        if (min(s+t)>=0 and sum(s)==sum(t)==1 and
            all(dot(x,y)==0 for y in eq[2:]) and dot(g,s)>e and dot(g,t)<-e):
            return ('conflict',tuple(s),tuple(t))
    raise ArithmeticError('No verified certificate. Increase numerical precision or solve exactly.')

if __name__=='__main__':
    from collections import Counter
    if not __debug__:raise SystemExit('Enable assertions')
    sample=[(0,0),(0,4),(1,-2)]
    ans=decide(sample,1)
    assert ans==('score',F(1,4),(F(-3,2),),F(3,4)),ans
    for delta in [F(-1,10**6),F(1,10**6)]:
        assert not verify(sample,1,ans[1],ans[2],ans[3]+delta)
    assert decide(sample,F(99,100))[0]=='conflict'
    assert decide([(0,-1),(0,1)],1)[0]=='constant'
    rng=random.Random(63225)
    counts=Counter()
    for d in (0,1,2):
        for j in range(120):
            test=[tuple(rng.randrange(-4,5) for i in range(d+1)) for _ in range(rng.randrange(3,12))]
            counts[decide(test,F(1+j%4,2))[0]]+=1
    assert min(counts[k] for k in ('constant','conflict','score'))>0
    print('PASS  boundary examples, two altered certificates and 360 polytopes',dict(counts))

