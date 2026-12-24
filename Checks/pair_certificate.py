"""Independent exact checks of pair calibration and delayed products.

Run python3 -B Checks/pair_certificate.py from the replication directory.
Only the standard library is needed. The parameter check uses projected
convex combinations, with no imported formula for a supporting form.
Use certify(vertices, centres, errors) for one polygon and a collection
of independent rectangular boxes of half-differences. Inputs must use
the same normalisation. Supply integers, fractions or decimal strings.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb

SIGNS = list(product((-1, 1), repeat=2))


def pairs(A):
    def exact(x):
        if not isinstance(x, (F, int, str)) or isinstance(x, bool):
            raise ValueError("use integers, fractions or decimal strings")
        return F(x)
    a = [tuple(map(exact, x)) for x in A]
    if not a or any(len(p) != 2 for p in a):
        raise ValueError("nonempty list of two-dimensional inputs required")
    return a


def segment(U):
    """Find a non-negative point on one of the segments, or return None.

    If the hull meets the closed non-negative quadrant it has a boundary
    point in that quadrant (move north-east). This needs at most two rows.
    """
    for i, j in combinations_with_replacement(range(len(U)), 2):
        lo, hi = F(0), F(1)
        for a, b in zip(U[i], U[j]):
            if a > b:
                lo = max(lo, -b / (a-b))
            elif a < b:
                hi = min(hi, b / (b-a))
            elif a < 0:
                hi = -1
        if lo <= hi:
            return i, j, lo
    return None


def separate(U):
    """Return a strictly separating unit-sum direction if one exists."""
    lo, hi = F(0), F(1)
    for a, b in U:
        if a >= 0 and b >= 0:
            return None
        if a > b:
            hi = min(hi, -b / (a-b))
        elif a < b:
            lo = max(lo, b / (b-a))
    if lo < hi:
        return (lo+hi)/2, 1-(lo+hi)/2
    return None


def certify(vertices, centres, errors):
    """Certify containment in every independent choice of trial points.

    Return (True, witnesses) or (False, counterexample). Each success row
    records a vertex index, an orthant, trial indices i,j and a weight t
    on trial i (weight 1-t on j). On failure the returned signed direction
    separates that vertex from all trial points at the adverse corners.
    Failure only concerns the convex hull of these records.
    """
    V, C, D = map(pairs, (vertices, centres, errors))
    if len(C) != len(D) or any(min(d) < 0 for d in D):
        raise ValueError("one non-negative error pair needed per centre")
    result = []
    for k, v in enumerate(V):
        for signs in SIGNS:
            U = [tuple(s*(x-y)-z for s, x, y, z in zip(signs, c, v, d))
                 for c, d in zip(C, D)]
            row = segment(U)
            ray = separate(U)
            if row is None:
                if ray is None:
                    raise ArithmeticError("missing dual certificate")
                direction = tuple(s*u for s, u in zip(signs, ray))
                corners = [tuple(x-s*z for x, s, z in zip(c, signs, d))
                           for c, d in zip(C, D)]
                assert all(sum(w*(x-y) for w, x, y in zip(direction, p, v)) < 0
                           for p in corners)
                return False, (k, signs, direction, corners)
            i, j, t = row
            assert ray is None and 0 <= t <= 1
            assert all(t*a+(1-t)*b >= 0 for a, b in zip(U[i], U[j]))
            result.append((k, signs, i, j, t))
    return True, result


def corners_contain(vertices, centres, errors):
    """Slow comparison for small examples. Test every box corner choice."""
    V, C, D = map(pairs, (vertices, centres, errors))
    boxes = [[(x+s*u, y+t*v) for s, t in SIGNS]
             for (x, y), (u, v) in zip(C, D)]

    def inside(p, points):
        x, y = p
        for a, b, c in combinations(points, 3):
            def turn(a, b):
                return (a[0]-x)*(b[1]-y)-(a[1]-y)*(b[0]-x)
            z = (turn(a, b), turn(b, c), turn(c, a))
            if sum(z) != 0 and (min(z) >= 0 or max(z) <= 0):
                return True
        for a, b in combinations_with_replacement(points, 2):
            if (a[0]-x)*(b[1]-y) == (a[1]-y)*(b[0]-x) and all(
                    min(i,j) <= k <= max(i,j) for i,j,k in zip(a,b,p)):
                return True
        return False

    return all(inside(p, points) for points in product(*boxes) for p in V)


def box_tests():
    # The outer polygon is the unit square. Four reference trials are
    # at the ends of the coordinate axes. Their half-width threshold is 1/4.
    c = [('2.5',0), ('-2.5',0), (0,'2.5'), (0,'-2.5')]
    for t, ok in [(0,True), ('0.249',True), ('0.25',True),
                  ('0.251',False), (1,False)]:
        d = [(t,t)]*4
        certified, witness = certify(SIGNS, c, d)
        assert certified == ok == corners_contain(SIGNS, c, d)
        if certified:
            assert len(witness) == 16
    # Asymmetric and degenerate cases including exact boundary contacts.
    V = [(0,0), (1,0), (0,1)]
    for C,D,ok in [
        (V, [(0,0)]*3, True),
        (V, [(0,0),(0,0),(0,'0.01')], False),
        ([(1,0),(0,1)], [(0,0)]*2, False),
        ([(-2,-2),(3,0),(0,3)], [(1,0),(0,'0.1'),('0.2',0)], True),
    ]:
        assert certify(V,C,D)[0] == ok == corners_contain(V,C,D)
    print("PASS  nine independent-box tests with exhaustive corner comparison")


def separation():
    # K is the unit cube intersected with ||y||_1 <= 2. At both signs
    # K supplies all four corners on each pair. The full all-ones vector
    # of half-differences would require y+ = 1 and y- = -1. In the hull
    # of the origin, the neutral cube, signed K and terminal zero readings,
    # only neutral points can have all coordinates equal to 1 or all -1.
    count = 0
    for n in (4,5,6,9,17):
        for i,j in combinations(range(n),2):
            for x,y in SIGNS:
                v = [0]*n
                v[i],v[j] = x,y
                assert max(map(abs,v)) == 1 and sum(map(abs,v)) == 2 < n
                assert [v[i],v[j]] == [x,y]
                count += 1
    print("PASS  projected square corners", count)


def projected_columns():
    # Coordinates (1, y_i, y_j, w). The attached cost triple is the
    # scale's constant term and its coefficients on x=a-1 and y=D-a.
    # Target face projects to the segment joining (0,-1) and (2,1).
    # All vertices of the cross-pair reading hexagon extend to full
    # vectors by setting the two groups constant. The same extension
    # works for the target face.
    hexagon = [(u,v) for u,v in product(range(-2,3), repeat=2)
               if abs(u-v) <= 1 and max(abs(u),abs(v)) == 2]
    assert len(hexagon) == 6
    cols = {(1,0,0,0):(0,0,0)}
    for u,v in hexagon:
        cols[1,u,v,0] = (1,0,0)
    for s in (-1,1):
        for u,v in [(0,-1),(2,1)]:
            cols[1,s*u,s*v,s] = (1,0,0)
        for k in (1,2):
            for t in (-2,2):
                cols[1,t,t,s*k] = (k,k,0)
            for u,v in hexagon:
                # Earlier identical columns dominate the delayed copy.
                cols.setdefault((1,u,v,s*k),(k,k,k))
    return cols


def det(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
          + a[1]*(b[2]*c[0]-b[0]*c[2])
          + a[2]*(b[0]*c[1]-b[1]*c[0]))


def projected_check():
    """Enumerate all bases without using the supporting inequalities."""
    cols = projected_columns()
    assert len(cols)==33, len(cols)
    # Symmetry reduces two weak signs to one positive state. At a fixed
    # target projection (0,0) or (-2,-1) a signal above one may be reduced
    # to one without increasing cost, by mixing with the origin or with
    # the neutral vertex (-2,-1) at scale one, respectively. In the latter
    # case y_i=-2 already implies a scale of at least one.
    tests = [((0,0,1),1), ((-2,-1,1),2)]
    # Required scale 1 + k(x+y)/2 for k=1,2.
    stats = []
    for target,k in tests:
        bases, feasible, equal = 0,0,0
        for keys in combinations(cols, 4):
            bases += 1
            a,b,c,d = [tuple(t-u for t,u in zip(col[1:],target)) for col in keys]
            weights = [det(b,c,d), -det(a,c,d), det(a,b,d), -det(a,b,c)]
            if max(weights) <= 0:
                weights = [-u for u in weights]
            den = sum(weights)
            if min(weights)<0 or den==0:
                continue
            feasible += 1
            assert all(sum(t*key[j] for t,key in zip(weights,keys))==den*v
                       for j,v in enumerate((1,)+target))
            A,B,C = (2*sum(w*cols[key][j] for w,key in zip(weights,keys))
                     for j in range(3))
            A,B,C = A-2*den,B-k*den,C-k*den
            # x>=0, 0<=y<=x, 3y<=x+2 has vertices (0,0),(1,1)
            # and recession rays (1,0),(3,1). Test every cost difference
            # at the two vertices and on the two rays. Matrix rank is four
            # because a feasible basis was found. Hence these tests include
            # all vertices of the compact simplex section.
            assert min(A,A+B+C,B,3*B+C)>=0
            if (A,B,C)==(0,0,0):
                equal += 1
        assert bases==comb(len(cols),4) and feasible>0 and equal>0
        stats.append((target,bases,feasible,equal))
    print("PASS  projected delayed bases (target, total, feasible, identically tight)",stats)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    box_tests()
    separation()
    projected_check()

