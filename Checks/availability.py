"""Independent menu restrictions imposed on the D1 witness game. No changes to R."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from deformation_lp import model, solve, aggregate, require

def check(h, a, L):
    r, b = 3, 3
    g, kap = r-h, (a+1)/(L+a+1)
    lam, alpha = L/(2*(L+1)), 1-b*kap
    c = F(4,9)
    cols, losses, quotas = model(h, g, b, a, L)
    # The other 11 purchases are always retained, including the empty one.
    cross = list(product(range(r),range(r,r+b)))
    substitutes = list(product(range(h),range(h,r)))
    relevant = cross + substitutes
    counts = Counter()
    for mask in range(1<<len(relevant)):
        banned = {q for i,q in enumerate(relevant) if (mask>>i)&1}
        alive = [j for j,q in enumerate(cols) if q not in banned]
        game = ([cols[j] for j in alive],losses[:,alive],quotas[:,alive])
        cover = {i for i,k in substitutes if (i,k) not in banned}
        affected = {i for i,j in cross if i<h and (i,j) in banned}
        forced = any(i>=h and (i,j) in banned for i,j in cross) or bool(affected-cover)
        u,v = len(cover),len(affected)
        def value(m):
            if forced: return F(1,2)
            w = aggregate(u,r-u,b,L,alpha,m)
            return max(w,lam,(1-kap*m/v)/2) if v else w
        if forced:
            pred = F(1,2)
        elif v:
            bill = b*(r-u)+v/kap+(u-v)*min(b,1/kap)
            pred = max(lam,(1-1/bill)/2)
        elif not u or alpha>=0:
            pred = c
        else:
            mstar = min(u/(u+(r-u)*b*kap),u*(r*b-1)/(r*b*kap*L-u*alpha))
            pred = value(mstar)
        solve(game,[],[],pred)
        counts['menus']+=1
        counts['same_as_c']+=int(pred==c)
        counts['half']+=int(pred==F(1,2))
        if u:
            for m in [F(1,5),F(2,3)]:
                solve(game,[game[2].sum(axis=0)],[m],value(m))
                counts['quotas']+=1
        else:
            require(value(F(0))==pred,'no substitute')
    print(f'PASS  n=6 h={h} a={a} L={L}',dict(counts),flush=True)
    return counts

if __name__=='__main__':
    total=Counter()
    for h in (1,2):
        for a,L in [(2,8),(3,8),(5,8),(5,12)]:
            total+=check(h,F(a),F(L))
    require(total['menus']==16384 and total['quotas']==24576,'counts')
    print('PASS  availability',dict(total), 'LPs',total['menus']+total['quotas'])

