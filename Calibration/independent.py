"""Independent check by explicit row deletions, Minkowski differences and integer tests.
A gift-wrapping routine works on each reduced list of vertices. The input and
reported certificates are the only shared data with panels.py.
"""
from pathlib import Path
from decimal import Decimal
from fractions import Fraction as F
import csv
root=Path(__file__).parent
def read(n):
    with (root/n).open() as fp:return list(csv.DictReader(fp))
def wrap(points):
    ps=set(points)
    h=[min(ps)]
    while True:
        a,b=h[-1]
        x,y=a,b
        for c,d in ps:
            cross=(x-a)*(d-b)-(y-b)*(c-a)
            if cross < 0 or (cross == 0 and (c-a)**2+(d-b)**2>(x-a)**2+(y-b)**2):
                x,y=c,d
        if (x,y)==h[0]:break
        assert (x,y) not in h
        h.append((x,y))
    assert len(h)>=3
    return h
def normals(h):
    return [(v-y,x-u) for (x,y),(u,v) in zip(h,h[1:]+h[:1])]
def diff(p,q):
    return wrap((x-u,y-v) for x,y in p for u,v in q)
def exposure(h,u,v):
    return max(u*x+v*y for x,y in h)
def check():
    data=list(csv.reader((root/'wine.data').read_text().splitlines()))
    x=[[int(Decimal(v)*10**6) for v in row] for row in data]
    vals={(int(r['class']),int(r['i']),int(r['j']),r['mode']):F(r['coefficient']) for r in read('pairs.csv')}
    assert len(vals)==936
    verified=0
    cases=set()
    for (k,i,j,mode),v in vals.items():
        if mode!='nominal':continue
        pos=[(r[i],r[j]) for r in x if r[0]==k*10**6]
        neg=[(r[i],r[j]) for r in x if r[0]!=k*10**6]
        hi,lo=wrap(pos),wrap(neg)
        pool=wrap(hi+lo)
        wx,wy=(max(z)-min(z) for z in zip(*pool))
        full=diff(pool,pool)
        dirs=normals(full)+[(1,0),(0,1),(-1,0),(0,-1)]
        def examine(plus,minus,drop):
            nonlocal verified
            body=diff(plus,minus)
            a='omit' if drop else 'nominal'
            b='both' if drop else 'box'
            z=vals[k,i,j,a]
            zz=vals[k,i,j,b]
            for u,v in dirs+normals(body):
                w=100*exposure(full,u,v)
                e=2*(abs(u)*wx+abs(v)*wy)
                s=100*exposure(body,u,v)
                for f,span,width,m in [(z,s,w,a),(zz,s-e,w+e,b)]:
                    gap=f.denominator*span-f.numerator*width
                    assert gap>=0,(k,i,j,m)
                    if gap==0:cases.add((k,i,j,m))
                verified+=1
        examine(hi,lo,False)
        # Deleting an interior point or a repeated vertex gives the nominal hull.
        # The nominal hull itself is also allowed in the at-most-one deletion mode.
        examine(hi,lo,True)
        for side,h,pts in [(1,hi,pos),(2,lo,neg)]:
            for z in h:
                if pts.count(z)==1:
                    hh=wrap(t for t in pts if t!=z)
                    examine(hh if side==1 else hi,lo if side==1 else hh,True)
    assert cases==set(vals)
    print('PASS  independent supporting directions',verified,'tight coefficients',len(cases))
    for rec in read('summary.csv'):
        tags=[1,2,3] if rec['class']=='all' else [int(rec['class'])]
        banned={2**(i-1)+2**(j-1) for (k,i,j,m),v in vals.items()
                if k in tags and rec['mode']==m and v<F(1,10)}
        covers=[b for b in range(8192) if all(b&pair for pair in banned)]
        size=min(b.bit_count() for b in covers)
        assert 13-size==int(rec['max_size_at_ten'])
        assert sum(b.bit_count()==size for b in covers)==int(rec['max_panels_at_ten'])
    print('PASS  16 minimum vertex-cover calculations')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
