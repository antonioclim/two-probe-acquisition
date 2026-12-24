"""One-off restoration with a fixed exact aggregate quota, see D10."""
from fractions import Fraction as F
from itertools import product
from repair import cheapest, check_lottery


def fixed(h, g, b, a, s, w, prices, m):
    """Same arguments and output as cheapest, with an extra exact quota m."""
    if type(m) not in (int,F) or not 0 <= m <= 1:
        raise ValueError('Quota must be an integer or Fraction in [0,1]')
    if cheapest(h,g,b,a,s,w,prices) is None:
        return None
    a,s,w,m=map(F,(a,s,w,m))
    L=2*s/(1-s)
    k=(a+1)/(a+1+L)
    p=1-2*w
    t=min(p,2*w/L)
    r=h+g
    I,W,B=range(1,h+1),range(h+1,r+1),range(r+1,r+b+1)
    weak=sum(prices.get(e,0) for e in product(W,B))
    layer,history,best={(0,0):weak},[],{}
    for i in I:
        sub,best[i]=min((prices.get((i,j),0),j) for j in W)
        full=sum(prices.get((i,j),0) for j in B)
        steps=[(0,0,full),(1,0,full+sub)]
        if p==t:
            steps.append((1,1,sub))
        nxt,prev={},{}
        for (u,v),amount in layer.items():
            for x,y,cost in steps:
                key=u+x,v+y
                if key not in nxt or amount+cost<nxt[key]:
                    nxt[key]=amount+cost
                    prev[key]=(u,v)
        history.append(prev)
        layer=nxt
    feasible=[(cost,u,v) for (u,v),cost in layer.items()
              if (u or m==0) and k*m>=v*p and r*b*p+m-b*min(k*m,u*t)<=1]
    if not feasible:
        return None
    expense,u,v=min(feasible)
    affected,covered=[],[]
    for i in reversed(I):
        x,y=history[i-1][u,v]
        if v!=y:
            affected.append(i)
        elif u!=x:
            covered.append(i)
        u,v=x,y
    left=m
    mass=dict.fromkeys(I,F(0))
    for i in affected+covered:
        mass[i]=min(left,t/k)
        left-=mass[i]
    if left:
        mass[(affected+covered)[0]]+=left
    lottery=dict.fromkeys(product(W,B),p)
    for i in I:
        lottery[i,best[i]]=mass[i]
        for j in B:
            lottery[i,j]=p-min(k*mass[i],t)
    lottery[h+1,r+1]+=1-sum(lottery.values())
    plan=expense,{e:x for e,x in lottery.items() if x}
    assert min(lottery.values())>=0 and sum(mass.values())==m
    check_lottery(plan,h,g,b,a,s,w,prices)
    return plan


def test():
    # For one or two masses the optimal bill can be obtained separately by
    # testing every split at a kink or endpoint. On each open interval the
    # bill is constant and required probability affine. An adjacent endpoint
    # has no greater bill and no greater probability requirement.
    count=0
    for h,g,b in [(1,1,2),(1,2,2),(2,1,2),(2,2,2)]:
        r=h+g
        I,W,B=range(1,h+1),range(h+1,r+1),range(r+1,r+b+1)
        for a,s,w in [(2,F(4,5),F(4,9)),(3,F(4,5),F(4,9)),
                      (5,F(4,5),F(23,50)),(5,F(1,2),F(2,5)),
                      (4,F(9,10),F(9,20))]:
            L=2*s/(1-s)
            k=(a+1)/(a+1+L)
            p,low=1-2*w,max(0,1-w*(1+s)/s)
            for m in (F(0),F(1,8),F(1,3),F(1,2),F(1),p/k):
                if m>1:
                    continue
                z=(p-low)/k
                cuts={F(0),m,z,m-z} if h==2 else {m}
                for seed in range(13):
                    prices={(i,j):(i*i+seed*j+i*j+3*seed)%7
                            for i in I for j in (*W,*B)}
                    prices.update({(i,j):(i*seed+j)%3 for i,j in product(W,B)})
                    values=[]
                    for x in cuts:
                        if 0<=x<=m:
                            weights=[x,m-x][:h]
                            used=m+g*b*p
                            cost=sum(prices[e] for e in product(W,B))
                            for i,y in zip(I,weights):
                                floor=max(p-k*y,low)
                                used+=b*floor
                                if y:
                                    cost+=min(prices[i,j] for j in W)
                                if floor:
                                    cost+=sum(prices[i,j] for j in B)
                            if used<=1:
                                values.append(cost)
                    plan=fixed(h,g,b,a,s,w,prices,m)
                    assert (plan[0] if plan else None)==min(values,default=None)
                    count+=1
    print('PASS  fixed-quota breakpoint comparisons',count)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    prices={(1,5):4,(2,5):9,(3,5):3,(1,4):6,(2,4):10,(3,4):8}
    for m in [F(0),F(21,50),F(1,2)]:
        ans=fixed(3,1,3,5,F(4,5),F(91,200),prices,m)
        print('Quota',m,'cost',ans[0] if ans else 'infeasible')
    test()
