"""Support restrictions at an exact quota. No change to the full benchmark.

Run python3 -B Quotas/availability.py [--lp] from the archive root.
The optional numerical tests need NumPy and SciPy. A blocked measurement
pair cannot be purchased, but counts in the benchmark in every model.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path

U, V = ('13', '14', '15'), ('23', '24', '25')
Z = '12'
X = U + V
B = ('13*','14*','15*')
AUX = '34'


def minimum(a, m, available):
    """Minimum normalised loss, None if no lottery has the required quota."""
    if (m > 0 and Z not in available) or (m < 1 and not (set(available)-{Z})):
        return None
    W = max(F(5,12), (2+m)/6, (5+m)*(a+1)/(3*(4*a+5)))
    if not set(V) <= set(available):
        return F(1,2)
    if not set(U) <= set(available):
        return max(W, (a+1)/(2*a+3), F(1,2)-m/6)
    return W


def verify(numeric):
    data = json.loads(Path(__file__).with_name('geometry_lp.json').read_text())
    names = tuple(data['purchases'])
    assert len(set(names)) == len(names) == 16
    other = set(names)-set(X)-{Z}
    # Pool only the nine identical columns outside 12 and the six targets.
    counts = Counter()
    for mask in range(1<<16):
        avail = {p for j,p in enumerate(names) if mask & (1<<j)}
        signature = tuple(p for p in (Z,)+X if p in avail)
        counts[signature + ((AUX,) if avail & other else ())] += 1
    assert len(counts) == 256 and sum(counts.values())==65536
    totals = Counter()
    for factor, radii in data['radii_by_dilation'].items():
        a = F(factor)
        costs = {}
        for label, raw in radii.items():
            r = list(map(F,raw))
            # Deliberately compute the benchmark before excluding any column.
            row = {p:(max(r)/y-1)/(a-1) for p,y in zip(names,r,strict=True)}
            assert len({row[p] for p in other})==1
            costs[label] = row
        assert set(costs)==set(X+B)
        for m in (F(0),F(1,3),F(2,3),F(1)):
            for keys, multiplicity in counts.items():
                lo = minimum(a,m,keys)
                totals['patterns'] += multiplicity
                totals['groups'] += 1
                if lo is None:
                    totals['impossible'] += multiplicity
                    assert not keys or (Z not in keys and m>0) or (keys==(Z,) and m<1)
                    continue
                totals['feasible'] += multiplicity
                # Independent lower certificate from the supplied row entries.
                # At fixed m each row is affine in just its target.
                f = {p:F(0) for p in X}
                for label,row in costs.items():
                    target = label[:2]
                    assert row[target]==0
                    off = {row[p] for p in names if p not in (Z,target)}
                    assert len(off)==1
                    h = off.pop()
                    cut = (m*row[Z]+(1-m)*h-lo)/h
                    f[target]=max(f[target],cut)
                assert all(p in keys or f[p]==0 for p in X)
                residual = 1-m-sum(f.values())
                assert residual>=0
                q = {**f,Z:m}
                if residual:
                    dst = next(p for p in keys if p!=Z)
                    q[dst] = q.get(dst,0)+residual
                assert sum(q.values())==1 and all(p in keys or not t for p,t in q.items())
                assert max(sum(row[p]*v for p,v in q.items()) for row in costs.values())==lo
                # A smaller ceiling either raises a positive or tight floor past
                # the total mass, or creates a positive floor at an excluded target.
                tight = [t[:2] for t,r in costs.items()
                         if m*r[Z]+(1-m-f[t[:2]])*r[AUX]==lo]
                assert tight and (residual==0 or any(p not in keys for p in tight))
                if numeric and a==3:
                    import numpy as np
                    from scipy.optimize import linprog
                    mat = np.array([[r[p] for p in keys]+[-1] for r in costs.values()],float)
                    eq = np.array([[1]*len(keys)+[0],[int(p==Z) for p in keys]+[0]],float)
                    c = np.eye(len(keys)+1)[-1]
                    rhs = np.array([1.,float(m)])
                    res = linprog(c,mat,np.zeros(9),eq,rhs,bounds=(0,None),method='highs-ds')
                    assert res.success
                    x,y,z = res.x,res.ineqlin.marginals,res.eqlin.marginals
                    err = max(-x.min(),(mat@x).max(),abs(eq@x-rhs).max(),y.max(),
                              (mat.T@y+eq.T@z-c).max(),abs(c@x-rhs@z),abs(res.fun-float(lo)))
                    assert err<=1e-9
                    totals['lp'] += 1
    assert totals['patterns']==13*4*65536
    assert totals['feasible']+totals['impossible']==totals['patterns']
    a,m=F(3),F(1,3)
    result={p:1+(a-1)*minimum(a,m,set(names)-{p}) for p in ('34','13','23')}
    assert list(result.values())==[F(281,153),F(17,9),F(2)]
    print('PASS  Availability',json.dumps(dict(totals),sort_keys=True))
    print('PASS  Excluding 34, 13 or 23 gives ratios 281/153, 17/9 or 2')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--lp',action='store_true',help='also solve all feasible pooled cases for a=3')
    verify(parser.parse_args().lp)
