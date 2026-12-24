"""Seven-probe procurement. Check the full tariff and the implemented lotteries."""
from pathlib import Path
import sys
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from repair_curve import curve
from repair_exact import fixed

C={(1,5):4,(2,5):9,(3,5):3,(1,4):6,(2,4):10,(3,4):8}
args=(3,1,3,5,F(4,5),F(91,200),C)
quote,cells=curve(*args)
def tariff(m):
    if m<F(28,100) or m>F(73,100): return None
    if m<F(42,100): return 23
    if m<=F(46,100): return 19
    if m<F(63,100): return 27
    return 24

def test(m,bill,q):
    assert min(q.values())>0 and sum(q.values())==1
    assert sum(C.get(e,0) for e in q)==bill
    assert sum(q.get((i,4),0) for i in [1,2,3])==m
    for j in [5,6,7]:
        assert (F(1)-q.get((4,j),0))/2<=F(91,200)
        for i in [1,2,3]:
            left=F(1)-q.get((i,j),0)
            assert max((left-F(3,7)*q.get((i,4),0))/2,F(4,9)*left)<=F(91,200)
points={F(i,100) for i in range(101)}
ends={F(x,100) for x in [0,28,42,46,63,73,100]}
for l,r,c in cells:
    assert not any(l<x<r for x in ends)
    assert c==tariff((l+r)/2)
    points.update((l,r,(l+r)/2))
for m in sorted(points):
    out=fixed(*args,m)
    assert tariff(m)==quote(m)==(None if out is None else out[0])
    if out is not None: test(m,*out)
assert min((c,l) for l,r,c in cells if l>=F(1,2) and c is not None)==(24,F(63,100))
assert quote(F(1,2))==27
q={(1,4):21,(2,4):21,(3,5):9,(3,6):9,(3,7):9,(4,6):9,(4,7):9,(4,5):13}
for move in (0,4):
    z={e:F(v,100) for e,v in q.items()}
    z[4,5]-=F(move,100)
    z[2,4]+=F(move,100)
    test(F(42+move,100),19,z)
print('PASS  complete bill curve,',len(points),'quotas and the 4-point transfer')
print('PASS  exact 50% costs 27, minimum 50% costs 24 at 63%, exact 46% costs 19')
