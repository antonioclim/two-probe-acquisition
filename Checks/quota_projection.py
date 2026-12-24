"""Independent exact check of the repair curve from the witness ratios.

Run from the root of the replication package with Python 3.
All weak cross-pairs must be present since the ceiling is below one half.
Enumerate every subset of the other cross-pairs and substitutes. For each
strong position draw its feasible polygon in (substitute mass, total mass)
using the raw witness inequalities. Add these polygons, cut by the residual
budget and project onto the aggregate quota. Compare the lower envelope of
the resulting priced closed intervals with the entire proposed curve.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import sys


def hull(points):
    order = sorted(set(points))
    if len(order) < 3:
        return tuple(order)
    def half(seq):
        chain = []
        for x,y in seq:
            while len(chain) >= 2:
                (u,v),(s,t) = chain[-2:]
                if (s-u)*(y-v) > (t-v)*(x-u):
                    break
                chain.pop()
            chain.append((x,y))
        return chain[:-1]
    return tuple(half(order)+half(reversed(order)))


def interval_builder(b,g,a,s,w):
    cap = 1+(a-1)*w
    best, second, helped = (a+1)/2, 1+(a-1)*s/(1+s), 1+(a-1)*(1-s)/2
    remaining = 1-g*b*(best-cap)/(best-1)
    @lru_cache(None)
    def local(c,sub):
        # x = substitute mass, y-x = total on the c available cross-pairs.
        # Average over these c pairs by symmetry. Missing targets have mass zero.
        rows = [(-1,0,0), (1,0,int(sub)), (1,-1,0), (0,1,1)]
        if not c:
            rows.append((-1,1,0))
        for R,H in [(best,helped), (second,F(1))]:
            # R - (R-1)*target - R*(1-1/H)*x <= cap.
            benefit = R*(1-1/H)
            if c:
                rows.append((R-1-c*benefit,1-R,c*(cap-R)))
            if c < b:
                rows.append((-benefit,0,cap-R))
        points = []
        for (u,v,z),(p,q,r) in combinations(rows,2):
            det = u*q-v*p
            if det:
                x,y = F(z*q-v*r,det), F(u*r-p*z,det)
                if all(i*x+j*y <= k for i,j,k in rows):
                    points.append((x,y))
        return hull(points)
    @lru_cache(None)
    def support(pattern):
        if remaining < 0:
            return None
        poly = ((F(0),F(0)),)
        for c,sub in pattern:
            poly = hull((x+u,y+v) for (x,y),(u,v) in product(poly,local(c,sub)))
        xs = [x for x,y in poly if y <= remaining]
        for (x,y),(u,v) in zip(poly,poly[1:]+poly[:1]):
            if min(y,v) < remaining < max(y,v):
                xs.append(x+(u-x)*(remaining-y)/(v-y))
        return (min(xs),max(xs)) if xs else None
    return support


def verify_plan(args,prices,m,plan,expected):
    assert (plan[0] if plan else None)==expected,(args,prices,m,plan,expected)
    if plan is None:
        return
    h,g,b,a,s,w = args
    q = plan[1]
    r = h+g
    assert min(q.values())>0 and sum(q.values())==1
    assert sum(prices.get(e,0) for e in q)==expected
    sub = [sum(x for (u,v),x in q.items() if u==i and h<v<=r) for i in range(1,r+1)]
    assert m is None or sum(sub)==m
    for i,j in product(range(1,r+1),range(r+1,r+b+1)):
        x,y = sub[i-1],q.get((i,j),0)
        R,H = (a+1)/2,1+(a-1)*(1-s)/2
        assert y+R*(1-y-x+x/H)<=1+(a-1)*w
        if i<=h:
            assert y+(1+(a-1)*s/(1+s))*(1-y)<=1+(a-1)*w


def audit(args,charges,count):
    h,g,b,a,s,w = args
    sub = tuple(range(h+1,h+g+1))
    opp = tuple(range(h+g+1,h+g+b+1))
    mandatory = tuple(product(sub,opp))
    visible = tuple(product(range(1,h+1),sub+opp))
    interval = interval_builder(b,g,a,s,w)
    menus = []
    for mask in range(1<<len(visible)):
        count['menus']+=1
        avail = {e for i,e in enumerate(visible) if mask>>i & 1}
        pattern = tuple(sorted((sum((i,j) in avail for j in opp),
                                any((i,k) in avail for k in sub)) for i in range(1,h+1)))
        bounds = interval(pattern)
        if bounds:
            menus.append((bounds,tuple(avail)+mandatory))
    count['feasible menus']+=len(menus)
    for prices in charges:
        count['curves']+=1
        raw = {}
        for bounds,menu in menus:
            cost = sum(prices.get(e,0) for e in menu)
            raw[bounds] = min(raw.get(bounds,cost),cost)
        free = cheapest(*args,prices)
        verify_plan(args,prices,None,free,min(raw.values(),default=None))
        quote,cells = curve(*args,prices)
        assert cells[0][:2]==(0,0) and cells[-1][:2]==(1,1)
        assert all((l==u if i%2==0 else l<u) and (not i or cells[i-1][1]==l)
                   for i,(l,u,_) in enumerate(cells))
        ends = sorted({x for t in raw for x in t}|{l for l,u,c in cells})
        probes = sorted(ends+[(l+u)/2 for l,u in zip(ends,ends[1:])])
        values = []
        for m in probes:
            expected = min((z for (l,u),z in raw.items() if l<=m<=u),default=None)
            assert [v for l,u,v in cells if l==u==m or l<m<u]==[expected]
            assert quote(m)==expected
            verify_plan(args,prices,m,fixed(*args,prices,m),expected)
            values.append(expected)
            count['points' if m in ends else 'intervals']+=1
            count['feasible tests']+=expected is not None
        for limit in set(raw.values()):
            ok = [z is not None and z<=limit for z in values]
            components = sum(x and not y for x,y in zip(ok,[False]+ok))
            assert components <= (1 if w<s/(1+s) else h+1)
            assert all(not ok[i] or (ok[i-1] and ok[i+1]) for i in range(1,len(ok),2))
            count['budget levels']+=1


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    from repair_curve import curve
    from repair_exact import fixed
    from repair import cheapest
    count = Counter()
    eps = F(1,10**18+3)
    for h,g,b in [(1,1,2),(2,1,2),(2,2,2),(3,1,2),(2,1,3),(1,2,3)]:
        rb = (h+g)*b
        edges = list(combinations(range(1,h+g+b+1),2))
        tariffs = [{}, {e:1 for e in edges}]
        tariffs += [{(i,j):F((i*7+j*3+d*i*j)%11,(i+j+d)%5+1) for i,j in edges}
                    for d in (1,2)]
        for a,s in [(1+eps,F(1,2)), (F(3),F(2,3)),(F(3),F(4,5)),
                    (F(7),F(4,5)),(F(97),1-eps)]:
            levels = {F(0), F(1,2)-eps/10, F(91,200)}
            levels.update(base+delta for base in (s/(1+s), F(rb-1,2*rb))
                          for delta in (-eps,F(0),eps) if 0<=base+delta<F(1,2))
            for w in sorted(levels):
                count['profiles']+=1
                audit((h,g,b,a,s,w),tariffs,count)
    print('PASS  rational polygon projection',dict(count))
    for h in range(1,65):
        r=h+2
        charges = {(i,j):1 for i in range(1,h+1) for j in (h+1,h+2,r+1)}
        quote,cells = curve(h,2,2,3,F(2,3),F(2*r-1,4*r),charges)
        assert [(l,u) for l,u,c in cells if c is not None and c<=h]==[(F(i,r),)*2 for i in range(h+1)]
    print('PASS  exactly h+1 isolated affordable quotas for h=1,...,64')
