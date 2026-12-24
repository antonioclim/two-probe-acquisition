"""Finite tests of the weighted graph lemma, independent of the analytic induction.

Run with Python 3.11+ and no packages. The edge order is unrestricted. A
triangle charges its longest edge f(min(x,y)), with f(t)=t-beta*t*(1-t).
This tests the abstract residual condition, not geometric realisability.
"""
from itertools import combinations, permutations, product
from math import comb
from random import Random


def require(ok, *info):
    if not ok:
        raise ArithmeticError(*info)


class Grid:
    """Store each weight as an integer divided by d, with beta = 1/b."""
    def __init__(self, n, d, b):
        self.n, self.d, self.b = n, d, b
        self.edges = list(combinations(range(n), 2))
        ids = {e:i for i,e in enumerate(self.edges)}
        def edge(u, v):
            return ids[min(u,v), max(u,v)]
        self.pairs = [[(edge(u,w), edge(v,w)) for w in range(n) if w not in (u,v)]
                      for u,v in self.edges]
        # Multiply all charges and capacities by b*d*d.
        self.cost = [t*((b-1)*d+t) for t in range(d+1)]
        self.cap = [(d-t)*b*d for t in range(d+1)]
        self.K = n*n//4

    def order(self, weights):
        # If any ordering succeeds, an eligible edge may be moved to the
        # front. Only triangles containing that edge change owner, and
        # every other edge can only lose charges. No branching is needed.
        r = list(weights)
        result = []
        while True:
            for i,x in enumerate(r):
                if not x:
                    continue
                left = self.cap[x]
                for j,k in self.pairs[i]:
                    if r[j] and r[k]:
                        left -= self.cost[min(r[j],r[k])]
                        if left < 0:
                            break
                else:
                    result.append(i)
                    r[i] = 0
                    break
            else:
                return None if any(r) else tuple(result)

    def cut(self, r):
        # Recover one shore via the neighbours of vertex zero.
        shore = {v for (u,v),x in zip(self.edges,r) if u == 0 and x}
        return (len(shore)*(self.n-len(shore)) == self.K and
                all(x == self.d*((u in shore) != (v in shore))
                    for (u,v),x in zip(self.edges,r)))

    def check(self, r):
        require(sum(r) >= self.K*self.d, 'below threshold')
        feasible = self.order(r) is not None
        require(feasible == self.cut(r), 'cut characterisation',self.n,self.d,r)
        if feasible:
            require(sum(r)==self.K*self.d, 'excess',r)
        return feasible


def small_orders():
    # Directly bill triangles by their first edge in an explicit permutation.
    g = Grid(4,2,4)
    triangles = [tuple(g.edges.index(e) for e in combinations(t,2))
                 for t in combinations(range(4),3)]
    def test(sequence, r):
        due = [0]*6
        for triangle in triangles:
            if all(r[i] for i in triangle):
                first = min(triangle,key=sequence.index)
                smaller = min(r[i] for i in triangle if i != first)
                due[first] += 6*smaller + smaller**2
        return all(due[i]+8*x<=16 for i,x in enumerate(r))
    count = 0
    for r in product(range(3),repeat=6):
        labels = [i for i,x in enumerate(r) if x]
        possible = any(test(seq,r) for seq in permutations(labels))
        require(possible == (g.order(r) is not None), 'ordering',r)
        count += 1
    print('PASS  direct order comparison on',count,'labelled four-vertex arrays')


def exhaustive(n, d, b=4):
    g = Grid(n,d,b)
    count = hits = 0
    for r in product(range(d+1),repeat=len(g.edges)):
        if sum(r) >= g.K*d:
            count += 1
            hits += g.check(r)
    expected = comb(n,n//2)//(1 if n%2 else 2)
    require(expected == hits, 'missing cuts',n,d,hits)
    print(f'PASS  n={n} beta=1/{b} grid=1/{d} all={(d+1)**len(g.edges)} '
          f'at_or_above={count} feasible={hits} all balanced cuts')


def stress():
    # At exact equality redistribute tickets from a balanced cut onto
    # internal edges. Also add mass without compensating for it.
    rng = Random(26025)
    cases = 0
    for n in (6,7,8,9,10,12,16):
        d = 10000
        g = Grid(n,d,4 if n==6 else 5)
        for _ in range(24):
            side = set(rng.sample(range(n),n//2))
            r = [d*((u in side)!=(v in side)) for u,v in g.edges]
            require(g.check(r), 'known cut',n)
            cases += 1
            cross = [i for i,x in enumerate(r) if x]
            inside = [i for i,x in enumerate(r) if not x]
            for size in (1,d//2,d-1,rng.randrange(1,d)):
                trial = r.copy()
                trial[rng.choice(inside)] += size
                require(not g.check(trial), 'overweight',n)
                trial[rng.choice(cross)] -= size
                require(not g.check(trial), 'non-cut equality',n)
                cases += 2
            # Start with diffuse weights, then restore
            # the exact total using integer arithmetic.
            trial = [rng.randrange(d+1) for i in r]
            missing = g.K*d - sum(trial)
            indices = list(range(len(r)))
            rng.shuffle(indices)
            for i in indices:
                change = min(d-trial[i],max(-trial[i],missing))
                trial[i] += change
                missing -= change
                if not missing:
                    break
            require(sum(trial)==g.K*d,'rounding')
            g.check(trial)
            cases += 1
    print('PASS ',cases,'seeded exact cut, exchange, excess and diffuse tests on n=6,7,8,9,10,12,16')


def main():
    g = Grid(3,16,4)
    r = (9,8,16)
    require(sum(r)==33 and sum(r)>g.K*g.d and g.order(r)[0]==0, 'three-vertex exception')
    require(g.cap[9]==g.cost[8], 'tight long edge')
    print('PASS  n=3 beta=1/4 weights 9/16,1/2,1 sum 33/16 > 2')
    small_orders()
    for n,d in ((4,8),(5,2),(5,3),(6,1)):
        exhaustive(n,d)
    stress()
    print('PASS  finite residual checks only')


if __name__ == '__main__':
    main()
