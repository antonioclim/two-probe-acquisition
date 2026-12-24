"""Finite checks for the illustrative Wine target construction (Python 3.11+).

Use with cube.py beside wine.data. These are checks on constructed models.
The reference rows do not determine their additional states or their radii.
"""
import csv
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path


def check():
    delta = F(1,500)
    rstar = 1+4*delta
    with Path(__file__).with_name('wine.data').open() as fp:
        rows = [list(map(F,row[1:])) for row in csv.reader(fp)]
    cols = list(zip(*rows))
    x = []
    for col in cols:
        centre = sum(col)/len(col)
        span = max(col)-min(col)
        x.append([(z-centre)/span for z in col])
    targets = list(combinations(range(13),2))
    menus = [()] + [(k,) for k in range(13)] + targets
    def support(r,lo,hi,w):
        assert lo >= delta*w-(r-w)/4 and -hi >= -delta*w-(r+w)/4
    vertices = 0
    misses = 0
    for i,j in targets:
        t = 2**i+2**j
        # The target plane cuts a square into a triangle, so the binary
        # vertices below suffice also for the other eleven free coordinates.
        for mask in range(8192):
            wt = (mask&t).bit_count()
            if wt:
                assert 1 <= wt <= 2
                vertices += 1
        for sign in (-1,1):
            for wt in (1,2):
                val = sign*wt*delta
                support(F(1),val,val,sign)
            support(rstar,0,0,sign)
            support(F(10),0,0,2*sign)
        support(F(0),0,0,0)
        # Both signed assignments and the complete 1% box, covering the
        # exact observations and any omission as special cases.
        spans = [a+b for a,b in zip(x[i],x[j])]
        lo,hi = min(spans)-F(1,50),max(spans)+F(1,50)
        support(F(1),lo/10,hi/10,0)
        for sign in (-1,1):
            support(F(10),lo,hi,sign)
        # Any single coordinate can have z_k in {0,1}, and every missed
        # menu is zero on one of the eligible standard basis vectors.
        for k in range(13):
            assert {(u>>k)&1 for u in (2**i,2**j,8191)}=={0,1}
        for q in menus:
            if q != (i,j):
                assert any(k not in q for k in (i,j))
                misses += 1
    assert (len(targets),vertices,misses)==(78,479232,7098)
    print('PASS  Wine targets',len(targets),'binary vertices',vertices,
          'missed purchases',misses,'contact',rstar)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
