"""Exact fixed-quota and total variation checks. Python 3.11+, no third-party packages.

The two computations compared here use (i) the losses of each pure purchase
reconstructed from the stored radii, and (ii) the closed forms. In a retained game
each inequality gives a lower bound on one coordinate of the lottery, since
all non-target entries except 12 are equal. We verify this before using it.
The test grids are finite. The proofs also cover unlisted completions.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json

ZERO, ONE, HALF, BASE = F(0), F(1), F(1,2), F(5,12)
Z = '12'
U, V = ('13','14','15'), ('23','24','25')
X = U + V
B = tuple(k+'*' for k in U)
N = V+U+B
subsets = [i for i in range(1,512)]
coverage = Counter()


def check(ok, *msg):
    if not ok:
        raise ArithmeticError(*msg)


def rows(a, raw, names):
    # The middle and last entries are the affine constant and slope in
    # q_target >= c - h*s after the quota has been substituted.
    out = {}
    check(set(raw)==set(N) and len(names)==16, 'input size')
    for key in N:
        data = dict(zip(names,map(F,raw[key]),strict=True))
        best = max(data.values())
        L = {q:(best/r-1)/(a-1) for q,r in data.items()}
        other = {L[q] for q in names if q not in (key[:2],Z)}
        check(len(other)==1 and L[key[:2]]==0,'row structure')
        z = other.pop()
        out[key] = (L, ONE-L[Z]/z, ONE/z)
    return out


def affine(A,m):
    return [(n[:2], ONE-A[n][1]*m, A[n][2]) for n in N]


def formula(a,m):
    return max(BASE, (2+m)/6, (5+m)*(a+1)/(3*(4*a+5)))


def cap(a,h):
    return min(ONE,6*h-2,3*(4*a+5)*h/(a+1)-5)


def floors(lines,h):
    req = dict.fromkeys(X,ZERO)
    for k,c,s in lines:
        req[k] = max(req[k], c-s*h)
    return req


def point(m,q,z='34'):
    p = {Z:m, **q}
    p[z] = 1-sum(p.values())
    check(min(p.values())>=0,'infeasible point')
    return p


def distance(p,q):
    return sum(abs(p.get(i,ZERO)-q.get(i,ZERO)) for i in p.keys() | q.keys())/2


def values(A,q):
    return {n:sum(r[k]*v for k,v in q.items() if v)
            for n,(r,_,_) in A.items()}


def levels(lines, W):
    # Enumerate intersections, truncation points and an interior point of
    # each interval. Beyond 1/2 every quota slice is the whole simplex slice.
    events = {W,HALF}
    for _,c,s in lines:
        if W < c/s < HALF:
            events.add(c/s)
    for (i,c,s),(j,d,r) in combinations(lines,2):
        if i==j and s!=r and W<(c-d)/(s-r)<HALF:
            events.add((c-d)/(s-r))
    e = sorted(events)
    return sorted(events | {(x+y)/2 for x,y in zip(e,e[1:])} | {F(3,5)})


def mask_requirements(lines,h,req):
    # A missing strictly positive floor gives a strict increase in residual
    # mass. At W the same slack permits a strictly smaller ceiling by continuity.
    return {sum(1<<j for j,(k,c,s) in enumerate(lines) if k==i and c-h*s==v)
            for i,v in req.items() if v>0}


def minimum(masks):
    return min(code.bit_count() for code in subsets
               if all(code & targets for targets in masks))


def verify_case(a,m,A):
    l, b, k = min(HALF,F(5,4)/(a+1)), max(HALF,2*a/(2*a+3)), 3/(2*a+3)
    W = formula(a,m)
    lines = affine(A,m)
    opt = point(m,floors(lines,W))
    check(opt['34']==0 and max(values(A,opt).values())==W,'primal optimum',a,m)
    n = 1 if m==1 else 3 if m>=b else 6
    zone = a>F(3,2) and l<m<k
    static = mask_requirements(lines,W,opt | {Z:ZERO})
    # For m=1, W=1/2 is attained only by the A rows on the singleton slice.
    if m==1:
        static = {sum(1<<j for j,nm in enumerate(N) if A[nm][0][Z]==W)}
    all_levels = set(static)
    check(minimum(static)==n,'cardinality at the optimum',a,m)
    coverage['exact_'+str(n)] += 1
    for target in X:
        if not opt[target]:
            continue
        p = opt.copy()
        p[target] /= 2
        for other in X:
            if other!=target:
                p[other] += opt[target]/10
        check(sum(p.values())==1 and p[Z]==m, 'missing-target witness')
        check(max(v for key,v in values(A,p).items() if key[:2]!=target)<W,
              'missing target leaves no improvement',a,m,target)
        coverage['missing_target_moves'] += 1
    for h in levels(lines,W):
        f = floors(lines,h)
        p = point(m,f)
        r = point(m,f,'35')
        top = cap(a,h)
        D = min(12*h-5,top-m)
        check(D==p['34']==distance(opt,p)==distance(p,r),'diameter',a,m,h)
        check(max(values(A,p).values())==min(h,HALF),'full loss')
        check(0<=D<=min(ONE-m,F(66,5)*(h-W)), 'Lipschitz bound')
        # A lower quota has a different diameter. Check endpoint witnesses.
        upper = point(top, floors(affine(A,top),h))
        check(upper['34']==0 and distance(p,upper)==top-m,'lower-quota diameter')
        check(max(values(A,upper).values())<=h,'upper endpoint')
        all_levels.update(mask_requirements(lines,h,f))
        coverage['level_tests'] += 1
    expected = 9 if zone else n
    check(minimum(all_levels)==expected,'minimum over all ceilings',a,m)
    coverage['curve_'+str(expected)] += 1
    coverage['mask_tests_per_criterion'] += 511
    if zone:
        cross = m*(a+1)/3
        lam = (a+1)/(2*a+3)
        check(W<cross<lam<HALF-m/6,'strict band')
        for h,active in [((W+cross)/2,V+B),((cross+lam)/2,V+U)]:
            p = point(m,floors(lines,h))
            rest = [q for q in A[N[0]][0] if q not in X+(Z,)]
            D = p['34']
            p.update(dict.fromkeys(rest,D/9))
            check(len(p)==16 and min(p.values())>0 and sum(p.values())==1,'full support')
            check(distance(p,opt)==D,'witness TV')
            L = values(A,p)
            check(max(L.values())==h and {n for n in L if L[n]==h}==set(active),'active set')
            for n in active:
                q = p.copy()
                x = n[:2]
                # Move less than the least positive slack times a safe factor.
                delta = min([q[x]]+[h-v for v in L.values() if v<h])/2
                q[x] -= delta
                q['34'] += delta
                v = values(A,q)
                check(v.pop(n)>h and max(v.values())<=h and distance(q,opt)==D+delta,
                      'deletion witness',a,m,n)
                coverage['strict_deletions'] += 1


def examples(A):
    a = F(3)
    h = F(21,50)
    def tickets(total,z,u,v,other):
        p = {Z:F(z,total),'34':F(other,total)}
        p.update(dict.fromkeys(U,F(u,total)))
        p.update(dict.fromkeys(V,F(v,total)))
        check(sum(p.values())==1,'ticket total')
        return p
    m = F(1,3)
    x = tickets(600,200,33,96,13)
    y = tickets(600,213,33,96,0)
    opt = point(m,floors(affine(A,m),formula(a,m)))
    check(distance(opt,x)==distance(x,y)==F(13,600),'600 tickets')
    check(cap(a,h)==y[Z]==F(71,200) and max(values(A,x).values())==h==max(values(A,y).values()),
          'ratio ceiling')
    check(y==tickets(200,71,11,32,0),'equivalent draws')
    tiny = point(m,floors(affine(A,m),formula(a,m)+F(1,10000)))
    check(distance(opt,tiny)==F(51,40000),'legacy example')
    m = F(47,150)
    W = formula(a,m)
    opt = point(m,floors(affine(A,m),W))
    bad = tickets(1800,564,99,288,75)
    good = tickets(1800,564,100,288,72)
    check(bad[Z]==good[Z]==m and W==F(1594,3825),'quota')
    check(max(values(A,good).values())==h and distance(opt,good)==F(1,25),'1800 tickets')
    loss = values(A,bad)
    check(max(loss[n] for n in V+B)==h and max(loss.values())==F(1513,3600)==h+F(1,3600),
          'omitted constraints')
    check(distance(opt,bad)==F(1,24),'spurious distance')
    check(distance(good,bad)==F(1,600),'three tickets')
    print('PASS  Ratio 1.84, 600 and 1800 tickets, excess 1/3600 and TV 51/40000')


def sharpness():
    # A separate rational check of the limiting family, not a geometry run.
    prev = ZERO
    for k in range(1,31):
        a = F(3,2) + F(1,10**k)
        lam = (a+1)/(2*a+3)
        m = HALF
        W = formula(a,m)
        h = (W+lam)/2
        check(W<h<lam, 'interior point')
        D = 1-m-3*((1-2*h)+max(ZERO,1-2*h-m/3,1-h/lam))
        check(D==min(12*h-5,cap(a,h)-m), 'limiting family')
        ratio = D/(h-W)
        check(prev < ratio < F(66,5) and ratio==12+3/(a+1), 'sharp constant')
        prev = ratio
    check(F(66,5)-prev<F(1,10**30), 'convergence')
    print('PASS  30 rational interior slopes approaching 66/5 from below')


def main():
    sharpness()
    data = json.loads(Path(__file__).with_name('geometry_lp.json').read_text())
    for key,raw in data['radii_by_dilation'].items():
        a = F(key)
        A = rows(a,raw,data['purchases'])
        m0,b,k = min(HALF,F(5,4)/(a+1)),max(HALF,2*a/(2*a+3)),3/(2*a+3)
        markers = {ZERO,ONE,HALF,m0,b,k,F(1,3),F(47,150),F(71,200)}
        ordered = sorted(markers)
        grid = {x+d for x in markers for d in (ZERO,F(1,10**10),-F(1,10**10)) if 0<=x+d<=1}
        grid.update((x+y)/2 for x,y in zip(ordered,ordered[1:]))
        grid.update(F(i,64) for i in range(65))
        for m in sorted(grid):
            verify_case(a,m,A)
        if a==3:
            examples(A)
    print('PASS  Counts',json.dumps(dict(coverage),sort_keys=True))
    print('PASS  Rational sublists, branches, ties, omitted targets, full-support witnesses and both diameters')


if __name__=='__main__':
    main()
