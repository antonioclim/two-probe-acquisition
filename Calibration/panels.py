"""Exact two-assay reference coverage. Run without options to check three stored CSVs.
--write replaces the three derived tables only. No requests to a remote service.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from math import gcd
import hashlib,sys,csv,io
root=Path(__file__).resolve().parent
XFILE=root/'wine.data'
assert hashlib.sha256(XFILE.read_bytes().replace(b'\r\n',b'\n')).hexdigest()=='6be6b1203f3d51df0b553a70e57b8a723cd405683958204f96d23d7cd6aea659'
rows=[(int(f[0]),[F(x) for x in f[1:]]) for f in csv.reader(XFILE.read_text().splitlines())]
assert len(rows)==178 and all(len(xs)==13 for _,xs in rows)
groups=(1,2,3)
assert [sum(y==k for y,x in rows) for k in groups]==[59,71,48]
q=10**6
X=[tuple(int(t*q) for t in xs) for _,xs in rows]
assert all(a*q==b for (_,xs),us in zip(rows,X) for a,b in zip(xs,us))
ids=tuple(range(1,14))
edges=tuple(combinations(ids,2))
separators=[
 [443,-2,811,-1020,384,-82,331,-357,-369,247,-79,473,509,-663],
 [-224,-217,-1034,1110,-231,227,540,20,-19,-2462,971,-491,-1480,874],
 [603,-110,563,-366,-258,470,-1598,-196,675,509,-334,-518,-342,0]]
def separate(k):
    coeff=separators[k-1]
    cols=list(zip(*X))
    mins=[min(t) for t in cols]
    spans=[max(t)-min(t) for t in cols]
    def score(x):
        return coeff[-1]+sum(d*F(u-m,s) for d,u,m,s in zip(coeff,x,mins,spans))
    m=min(score(x)*(1 if y==k else -1) for (y,_),x in zip(rows,X))
    assert m>0
    return m

def hull(points):
    p=sorted(set(points))
    def half(seq):
        chain=[]
        for u,v in seq:
            while len(chain)>=2:
                (a,b),(c,d)=chain[-2:]
                if (c-a)*(v-b)>(d-b)*(u-a):break
                chain.pop()
            chain.append((u,v))
        return chain[:-1]
    h=half(p)+half(reversed(p))
    assert len(h)>=3
    return h

def dirs(pts,drop=False):
    normals={(1,0),(0,1)}
    def add(h):
        for (u,v),(x,y) in zip(h,h[1:]+h[:1]):
            g=gcd(v-y,x-u)
            normals.add(((v-y)//g,(x-u)//g))
    h=hull(pts)
    add(h)
    if drop:
        # Removing a non-vertex or a duplicate vertex leaves the hull unchanged.
        for p in h:
            if pts.count(p)==1:add(hull([x for x in pts if x!=p]))
    return normals|{(-x,-y) for x,y in normals}

def scan(e,k):
    i,j=e
    pts=[(x[i-1],x[j-1]) for x in X]
    pos=[z for z,(y,_) in enumerate(rows) if y==k]
    neg=[z for z,(y,_) in enumerate(rows) if y!=k]
    normal=dirs(pts)
    for indices in (pos,neg):
        normal.update(dirs([pts[z] for z in indices],True))
    b1,b2=(max(s)-min(s) for s in zip(*pts))
    best={}
    for u,v in sorted(normal):
        scores=[u*x+v*y for x,y in pts]
        width=max(scores)-min(scores)
        p0,p1=sorted(pos,key=lambda z:-scores[z])[:2]
        n0,n1=sorted(neg,key=lambda z:scores[z])[:2]
        raw=scores[p0]-scores[n0]
        hurt,deleted=min((scores[p1]-scores[n0],p0+1),(scores[p0]-scores[n1],n0+1))
        for mode,span,drop,noise in [('nominal',raw,0,0),('box',raw,0,1),('omit',hurt,deleted,0),('both',hurt,deleted,1)]:
            err=2*noise*(abs(u)*b1+abs(v)*b2)
            rho=F(100*span-err,100*width+err)
            val=(rho,drop,u,v,span,width,err)
            if mode not in best or val<best[mode]:best[mode]=val
    return best

def panel(d):
    scores={}
    for h in range(2,14):
        v=[]
        for subset in combinations(ids,h):
            value=min(d[e] for e in combinations(subset,2))
            v.append((value,subset))
        high=max(t[0] for t in v)
        tops=[z for x,z in v if x==high]
        scores[h]=high,len(tops),tops[0],sum(10*x>=1 for x,z in v)
    return scores

def entries():
    pairs=[['class','mode','i','j','coefficient','omitted_row','normal_i','normal_j','signed_span','width','error_times_100']]
    panels=[['class','mode','size','best_coefficient','optima','first_panel','passing_at_ten']]
    summary=[['class','mode','full_coefficient','limiting_pair','min_factor','edges_at_ten','max_size_at_ten','max_panels_at_ten','first_at_ten']]
    results={}
    for k in groups:
        print('PASS  class',k,'strict 13-dimensional margin above',int(separate(k)))
        for e in edges:
            for mode,(r,omit,u,v,span,width,err) in scan(e,k).items():
                pairs.append([k,mode,*e,r,omit,u,v,span,width,err])
                results.setdefault((k,mode),{})[e]=r
    for mode in ('nominal','box','omit','both'):
        results['all',mode]={e:min(results[k,mode][e] for k in groups) for e in edges}
    for (k,mode),d in results.items():
        score=panel(d)
        passing=[n for n in score if score[n][3]]
        n=max(passing)
        f=min(d,key=d.get)
        best,tied,opt,count=score[n]
        s=lambda r:' '.join(map(str,r))
        ok=[w for w in combinations(ids,n) if all(10*d[e]>=1 for e in combinations(w,2))]
        assert len(ok)==count and all(score[j][0]>=score[j+1][0] for j in range(2,13))
        summary.append([k,mode,d[f],s(f),1/d[f] if d[f]>0 else 'never',score[2][3],n,count,s(ok[0])])
        for h,(v,m,first,c) in score.items():
            panels.append([k,mode,h,v,m,s(first),c])
        print(k,mode,'full',d[f],'edge',f,'at 10',n,'passing panels',count)
    return {'pairs.csv':pairs,'panels.csv':panels,'summary.csv':summary}

if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--write']):raise SystemExit('Use python3 -B panels.py [--write]')
    for file,table in entries().items():
        out=io.StringIO()
        csv.writer(out,lineterminator='\n').writerows(table)
        if '--write' in sys.argv:(root/file).write_bytes(out.getvalue().encode())
        assert (root/file).read_text()==out.getvalue(),file
        print('PASS ',file,len(table)-1,'rows')

