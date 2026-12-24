"""Exact audit for the partially covered symmetric profile.

Run python3 -B Checks/partial_calibration.py. Standard library only.
The analytic comparison to arbitrary completions is separate.
"""
from fractions import Fraction as F
from itertools import combinations, product


def sharp(a,tau,rho):
    """Return the exact worst best-pair radius in the specified class."""
    a,tau,rho = map(F,(a,tau,rho))
    if not (a>1 and 0<rho<=1 and tau>=1+rho*(a-1)):
        raise ValueError("outside the admissible calibration region")
    return 1+min((tau-1)/(1+rho),a-1,(2*a-1)/3)


def columns(rho):
    # Reading difference y_i-y_j, signal, and generator.
    out = [(0,0,'origin')]
    for sign in (-1,1):
        out.extend([(sign,sign,'face'), (sign,0,'neutral'),
                    (0,sign,'constant'), (0,2*sign,'terminal')])
        for w in (-1,1):
            out.append((rho*sign,w,'partial'))
    return out


def cofactors(ids,rho):
    a,b,c = [columns(rho)[i][:2] for i in ids]
    def area(p,q):
        return p[0]*(q[1]-1)-q[0]*(p[1]-1)
    return area(b,c),area(c,a),area(a,b)


def costs(l,rho):
    # Write M=1+l. Lowering a and tau independently to these lower
    # bounds only decreases costs. The enlarged range need not itself
    # be an admissible public profile.
    a = max(1+l,(3*l+1)/F(2))
    t = 1+l*(1+rho)
    return {'origin':0,'face':1,'neutral':1,'constant':a,
            'terminal':2*a,'partial':t}


def minimum(q,lo,hi):
    # A polynomial of degree at most two on a closed interval,
    # determined from its values at 0,1,2.
    c,z,h = q
    a = (h-2*z+c)/F(2)
    b = z-a-c
    candidates = [lo,hi]
    if a>0 and lo < -b/(2*a) < hi:
        candidates.append(-b/(2*a))
    return min(a*x*x+b*x+c for x in candidates)


def bases():
    # Project onto the DIFFERENCE of the target readings. Asking only
    # for equal coordinates at signal one relaxes the projected zero
    # problem. The latter is equivalent to weak signs by symmetry and
    # contraction. A basis has three columns for mass, difference and
    # signal. Rank is three from origin, neutral and target face.
    kinds = [c[2] for c in columns(0)]
    counts = [0,0,0]
    for ids in combinations(range(len(kinds)),3):
        counts[0] += 1
        left,right = [cofactors(ids,rho) for rho in (0,1)]
        for sign in (-1,1):
            # Each signed cofactor is affine in rho since only the
            # reading difference row depends on rho.
            data = [(sign*u,sign*(v-u)) for u,v in zip(left,right)]
            lo,hi = F(0),F(1)
            for u,v in data:
                if v>0:
                    lo = max(lo,F(-u,v))
                elif v<0:
                    hi = min(hi,F(-u,v))
                elif u<0:
                    hi = F(-1)
            if lo>hi or max(sum(u+v*x for u,v in data) for x in (lo,hi))<=0:
                continue
            counts[1] += 1
            def excess(l,rho):
                cost = costs(l,rho)
                return sum((u+v*rho)*(cost[kinds[i]]-1-l)
                           for i,(u,v) in zip(ids,data))
            # For 0<=l<=1 it suffices to check both endpoints.
            # Above 1 check its initial value and slope on that ray.
            for x,y in [(0,None),(1,None),(2,1)]:
                q = [excess(x,r)-(0 if y is None else excess(y,r))
                     for r in range(3)]
                assert minimum(q,lo,hi)>=0
                counts[2] += 1
    print("PASS  triples, signed feasible intervals, quadratic minima",*counts)


def contacts():
    # Exact attainment on the purchased pair. Full coordinates extend
    # by keeping readings constant in each of the two groups.
    count = 0
    active = set()
    for a,r in product(map(F,('1.01','1.5','2','3','5','10')),
                       map(F,('0.01','0.2','0.5','0.99','1'))):
        first = 1+r*(a-1)
        for t in (first,a,2*a,1+(1+r)*min(a-1,(2*a-1)/3)):
            if t<first:
                continue
            h = sharp(a,t,r)
            # One zero of both readings at signal one for each cap.
            # Coordinates are (scale, y_i, y_j, signal).
            options = [
                [(r,(1,0,-1,1)),(1,(t,0,r,1))],
                [(1,(0,0,0,0)),(1,(2*a,0,0,2))],
                [(1,(1,0,-1,1)),(1,(1,1,2,0)),(1,(2*a,-1,-1,2))]]
            for i,points in enumerate(options):
                mass = sum(w for w,_ in points)
                value = tuple(sum(F(w)*p[j] for w,p in points)/mass
                              for j in range(4))
                assert value[0]>=h and value[1:]==(0,0,1)
                if value[0]==h:
                    active.add(i)
            assert h in ((r+t)/(1+r),a,(2*a+2)/3)
            count += 1
    assert len(active)==3
    for r,ratio in [('1',F(17,9)),('0.5',F(59,27)),('0.2',F(67,27))]:
        assert 1+(sharp(3,3,r)-1)*F(8,9)==ratio
    print("PASS  exact contacts",count,"all three caps, six-probe values")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    bases()
    contacts()

