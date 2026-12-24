"""Independent exact conflict test on small finite hulls, Proposition 7.
Maximise one gap with equal readings and opposite gaps, by enumerating
bases of the d+3 equality constraints. Use small instances only.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations
from random import Random

def reduce_rows(matrix):
    r = 0
    a = [list(map(F, x)) for x in matrix]
    for i in range(len(a[0])-1):
        cand = next((k for k in range(r, len(a)) if a[k][i]), None)
        if cand is None: continue
        a[r], a[cand] = a[cand], a[r]
        a[r] = [x / a[r][i] for x in a[r]]
        for k in range(len(a)):
            if k != r and a[k][i]:
                a[k] = [x - a[k][i]*y for x,y in zip(a[k],a[r])]
        r += 1
        if r == len(a): break
    return None if any(x[-1] for x in a[r:]) else a[:r]

def exact(rows):
    n = len(rows)
    columns = list(zip(*rows))
    g = list(columns[-1])
    system = [[1]*n+[0]*n+[1],[0]*n+[1]*n+[1]]
    system += [list(x)+[-v for v in x]+[0] for x in columns[:-1]]
    system += [g+g+[0]]
    mat = reduce_rows(system)
    if mat is None: return None
    b = len(mat)
    best = None
    for inds in combinations(range(2*n), b):
        bs = reduce_rows([[eq[j] for j in inds]+[eq[-1]] for eq in mat])
        if bs is None or len(bs) != b or min(v[-1] for v in bs) < 0: continue
        v = [0]*(2*n)
        for j,eq in zip(inds,bs): v[j] = eq[-1]
        assert all(sum(x*y for x,y in zip(row,v)) == row[-1] for row in system)
        m = sum(s*t for s,t in zip(v,g))
        if best is None or m > best: best = m
    return best

def main():
    if not __debug__: raise SystemExit("Enable assertions")
    from score import decide, verify
    rng = Random(797)
    checks = Counter()
    for d in (0,1,2):
        for i in range(28):
            rows = []
            for t in range(4+i%2):
                v = rng.randrange(-3,4)
                y = [v, 2*v+1 if i%2 else rng.randrange(-3,4)][:d]
                rows.append(tuple(y + [rng.randrange(-5,6)]))
            if i%7 == 0: rows[1] = rows[0]
            m = exact(rows)
            trials = {F(1)}
            if m and m > 0: trials.update((m,m-F(1,10000),m+F(1,10000)))
            for e in sorted(trials):
                if e<=0: continue
                try: tag,*ans = decide(rows,e)
                except ArithmeticError:
                    checks["inconclusive"]+=1
                    assert m is not None and e==m+F(1,10000)
                    continue
                assert (tag=='conflict') == bool(m is not None and m>e)
                if tag=='score': assert verify(rows,e,*ans)
                checks[tag] += 1
                checks['binding'] += int(m==e)
    print('PASS  exact basis enumeration on 84 hulls',dict(checks))
    assert not checks['inconclusive']
    assert checks == Counter(constant=100,binding=71,conflict=115,score=66)
    triangle = [(0,0),(0,4),(1,-2)]
    tag,a,p,c = decide(triangle,1)
    assert tag=='score'
    for s in [-1,1]:
        assert not verify(triangle,1,a,p,c+F(s,10**24))
    assert not verify(iter([]),1,a,p,c)
    assert not verify(triangle,1,a,[],c)
    assert exact([(-1,2),(0,-2),(1,2)]) == 2
    print('PASS  boundary shifts, non-convex failure and malformed score checks')

main()
