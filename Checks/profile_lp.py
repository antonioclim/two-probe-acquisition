"""Independent exact tests for H2, S5.1 and S5.3. Standard Python 3.

We work in the purchased coordinates themselves. The input of each
small linear programme is a list of projected generators (r, w, y_Q).
In the centrally reflected graphs the lower edge at w=1, y_Q=0 is the
radius: averaging with a reflection and contracting gives the weak target,
and a terminal point at zero readings yields strict conflicts in the limit.
The last two labels in H2 are treated directly from their inequalities.
No import from the original programmes or their computed tables.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

stats = Counter()


def lp(points, a, key, scalar=None):
    """Minimise r with mass one, w=1 and y_Q=0 (or scalar y=-2*rho).

    Exact simplex started with the origin and terminal point, augmented by
    independent neutral readings or the negative endpoint at the threshold.
    Bland ordering and final checks of both certificates are used.
    """
    pts = sorted(set((F(r), F(w), *map(F, y)) for r, w, y in points))
    k = len(pts[0])-2
    zero = (0,)*k
    nr, nc = k+2, len(pts)
    basis = [pts.index((0, 0, *zero)), pts.index((2*a, 2, *zero))]
    if scalar is None:
        basis += [pts.index((1, 0, *(int(j == i) for j in range(k)))) for i in range(k)]
        target = (F(1), F(1), *map(F, zero))
    else:
        basis.append(pts.index((a, 1, -2)))
        target = (F(1), F(1), -2*scalar)
    cols = [(F(1), *p[1:]) for p in pts]
    cost = [p[0] for p in pts]
    rows = [list(z)+[b]+[F(i == j) for j in range(nr)]
            for i,(z,b) in enumerate(zip(zip(*cols), target))]

    def pivot(i, j):
        row = rows[i] = [v/rows[i][j] for v in rows[i]]
        for h in range(nr):
            c = rows[h][j]
            if h != i and c:
                rows[h] = [x-c*y for x,y in zip(rows[h],row)]
        basis[i] = j

    for i,j in enumerate(basis):
        pivot(i, j)
    seen = set()
    while True:
        assert tuple(basis) not in seen and min(row[nc] for row in rows) >= 0
        seen.add(tuple(basis))
        j = next((j for j in range(nc) if cost[j] <
                  sum(cost[s]*row[j] for s,row in zip(basis,rows))), None)
        if j is None:
            break
        _, _, i = min((row[nc]/row[j], basis[i], i)
                      for i,row in enumerate(rows) if row[j] > 0)
        pivot(i,j)
    price = sum(cost[s]*row[nc] for s,row in zip(basis,rows))
    dual = [sum(cost[s]*row[nc+1+j] for s,row in zip(basis,rows)) for j in range(nr)]
    assert all(sum(cols[s][i]*row[nc] for s,row in zip(basis,rows)) == b
               for i,b in enumerate(target))
    assert all(sum(x*y for x,y in zip(col, dual)) <= r for col,r in zip(cols,cost))
    assert sum(x*y for x,y in zip(target, dual)) == price
    stats[key] += 1
    return price


def hull(points, q):
    """Vertices after projection to zero, one or two dimensions."""
    u = sorted(set(tuple(y[i] for i in q) for y in points))
    if len(q)<2 or len(u)<=2:
        return set((u[0],u[-1]))

    def chain(seq):
        v = []
        for x,y in seq:
            while len(v)>1:
                (h,k),(j,l) = v[-2:]
                if (j-h)*(y-k) > (l-k)*(x-h):
                    break
                v.pop()
            v.append((x,y))
        return v
    return set(chain(u)+chain(reversed(u)))


def projected(c,d,q):
    zero = (0,)*len(q)
    C = hull(c,q) | {zero}
    for i in range(len(q)):
        C.add(tuple(int(i==j) for j in range(len(q))))
    D = hull(d,q)
    base = [(0,0,zero)] + [(1,0,y) for y in C]
    base += [(1,s,tuple(s*x for x in y)) for y in D for s in (-1,1)]
    return C,base


def products(a, C):
    return [(u*a,s*u,y) for u in (1,2) for y in C for s in (-1,1)]


def path_readings(n):
    # The rank inequalities reduce to increments of size at most one.
    # An anchored connected component of tight integer differences has
    # integer readings. A free component contradicts extremality.
    for y0 in range(-2*n,2*n+1):
        for steps in product((-1,0,1), repeat=n-1):
            y = [y0]
            for d in steps:
                y.append(y[-1]+d)
            if max(map(abs,y)) <= 2*n:
                yield tuple(y)


def ranks(n):
    out = []
    for t in range((n+1)//2):
        order = [t]
        while len(order)<n:
            x = len(order)
            d = -(x+1)//2 if x%2 else x//2
            order.append((t+d)%n)
        assert sorted(order)==list(range(n))
        out.append(tuple(order.index(i) for i in range(n)))
    return out


def h2(n,pairs,all_q):
    C = list(path_readings(n))
    faces = {}
    for i,j in pairs:
        D = [y for y in C if y[j]-y[i]==j-i and
             all(abs(z-h)<=n for h,z in enumerate(y))]
        assert all((min(u),max(u))==(k-n,k+n) for k,u in enumerate(zip(*D)))
        faces[i,j] = D
    for a in map(F, ('7/6','3','11/2')):
        M = (1+a)/2
        scale = M/a
        values = {}
        for edge in pairs:
            for q in all_q:
                cp,base = projected(C,faces[edge],q)
                values[edge,q] = lp(base+products(a,cp),a,'rank LPs')
        def change(order,q):
            return tuple(sorted(order[i] for i in q))
        for edge,q in product(pairs,all_q):
            visible = min(values[change(order,edge),change(order,q)] for order in ranks(n))
            # At the two extra labels the positive readings are all one.
            # The infimum in the negative label uses signal magnitude one,
            # purchased entries one and all remaining entries at their minima,
            # since every constraint increases with all these variables.
            y = [F(1) if i in q else 3-4*a for i in range(n)]
            common = scale*max([F(1)]+[(y[i]+y[j])/2+(a-1)*((i,j)==edge)
                                       for i,j in pairs])
            assert visible == (M if edge==q else 1)
            assert min(visible, common) == (M if edge==q else scale)
            stats['report comparisons'] += 2


def symmetric(n,all_q):
    A = range(n//2)
    B = range(n//2,n)
    i,j = 0,n//2
    C = [y for y in product(range(-2,3),repeat=n)
         if all(abs(y[h]-y[k])<=1 for h,k in product(A,B))]
    D = [y for y in C if y[i]-y[j]==1 and all(y[h]>=0 for h in A)
         and all(abs(y[k])<=1 for k in B)]
    for q in all_q:
        cp,base = projected(C,D,q)
        zero = (0,)*len(q)
        for a in map(F, ('11/10','2','3','7')):
            original = base+products(a,cp)
            extra = [(3*a,s*3,zero) for s in (-1,1)]
            assert lp(original+extra,a,'S5.1 LPs') == ((a+1)/2 if q==(i,j) else 1)
            const = products(a,[(x,)*len(q) for x in (-2,0,2)])
            for rho in map(F, ('1/7','1/2','7/9','1')):
                low = 1+rho*(a-1)
                if q==(i,):
                    assert lp(original,a,'scalar LPs',rho)==low
                high = 1+(1+rho)*min(a-1,(2*a-1)/3)
                for tau in sorted({low,a,high,2*a}):
                    assert tau>=low
                    new = [(tau,s,tuple(rho*x for x in y)) for y in cp for s in (-1,1)]
                    value = lp(base+const+new,a,'S5.3 LPs')
                    pred = min(a, (2*a+2)/3, (tau+rho)/(1+rho))
                    assert value == (pred if q==(i,j) else 1)
                    if q==(i,j):
                        for cap,c in enumerate((a,(2*a+2)/3,(tau+rho)/(1+rho))):
                            if c==value:
                                stats['attained cap '+str(cap)] += 1


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    for n in (4,5,6):
        pairs = list(combinations(range(n),2))
        all_q = [()] + [(i,) for i in range(n)] + pairs
        h2(n,pairs,all_q)
        symmetric(n,all_q)
        print('PASS  profiles through n =',n,dict(stats),flush=True)
