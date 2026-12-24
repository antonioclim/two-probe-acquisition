"""Exact identities and endpoint checks for the general bound for n >= 6."""
from fractions import Fraction as Q
import sympy as S
def check(test):
    if not test: raise ArithmeticError(str(test))
def zero(d):
    if S.cancel(S.together(d))!=0: raise ArithmeticError(d)
u,m,a,b,z,v,l,t,H,K,B,X=symbols=S.symbols('u m a b z v l t H K B X')
U=1+u
d=u/(a+1+2*u)
T=1+(a-1)*d
A=U+b
x=S.factor((T+A*d)/(T+A))
xp=S.factor((x-d)/T)
J=S.factor(x/xp-1)
zero(U-T/(1-2*d))
zero(J-u-u*b/(a+1+u))
zero(1/xp-(2+u+b+J))
c=(K-1)/(2*K)
kap=(K-1)/2
zero(K*(1+(K-H)*J/K-c/xp)-(1-(H-1)*u-(kap-(K-H-kap)*u/(a+1+u))*b))
zero((1-2*u)*(1-kap*b)-K*(1+(K-H)*J/K-c/xp)-u*(H-3+(2*kap-(K-H-kap)/(a+1+u))*b))
print("PASS  credit algebra and G7")
check(1-2*Q(1,8)-Q(1,8)**2-Q(9,8)*Q(1,4)==Q(29,64))
check(Q(29,64)-Q(11,8)/4==Q(7,64))
check(Q(64,29)*Q(11,8)==Q(88,29)<4)
zero((1-kap*b)/(S.Rational(29,64)-11*b/8)-S.Rational(64,29)-
     b*(S.Rational(88,29)-kap)/(S.Rational(29,64)-11*b/8))
D=u/(1-2*u)
def f(x): return x-B*x*(1-x)
fu=m*(1-2*u-u*u-(1+u)*B*(1-m))
Y=S.cancel((1-2*u)**2*((1+D)*fu-f(m-D))/u)
check(S.degree(Y,B)==1)
y0=Y.subs(B,0)
zero(y0-(1-m)*(1-2*u)-m*u*(1+u)*(1-2*u))
y=Y.subs(B,S.Rational(1,4))
zero(S.diff(y,m,2)-(1-2*u)*(2-u)/2)
slope=S.diff(y,m).subs(m,1)
zero(slope-u*(1-2*u)*(4*u+3)/4)
zero(y.subs(m,1)-slope-(1-2*u-2*u*u)/4)
check(1-2*Q(1,8)-2*Q(1,8)**2>0)
zero(1-(l-D)-(1+D)*(1-l)-D*l)
zero((1-2*u)*(K+t*D)-(K-(2*K-t)*u))
print("PASS  G10 absorption, G11 convexity, tangency and G12 mass identities")
check(2*Q(1,4)-Q(3,4)**2==-Q(1,16))
zero(S.Rational(1,5)*(H+(H-2)*S.Rational(5,4))-(H-1)*S.Rational(16,25)-(14-19*H)/100)
zero(f(m)-(1-(1+B)*(1-m))-B*(m-1)**2)
zero(H/(1+B)-1-(H-1-B)/(1+B))
for n in range(6,501):
    k=n*n//4
    h=n//2
    beta=Q(2,k-1)
    check(k-(n-1)**2//4==h and k-(n-2)**2//4==n-1)
    check(beta<=Q(1,4) and (n==6 or beta<=Q(1,5)))
    check(k-h-Q(k-1,2)<=Q(k-1,2))
    for j in (n-1,n):
        check(2*(j*j//4)>j*(j-1)//2)
    check(h/(1+beta)>1)
print("PASS  triangle, odd-step and equality identities; size checks n=6..500")
for aa in [2,3,5]:
    r=3; h=1; g=2; b=3; L=8
    kk=Q(aa+1,L+aa+1); alpha=1-b*kk
    c=Q(r*b-1,2*r*b)
    upper=min(Q(h,r),Q(h*(r*b-1),r*L))
    m=0 if alpha>0 else upper if alpha==0 else min(h/(h+g*b*kk),h*(r*b-1)/(r*b*kk*L-h*alpha))
    F=(r*b-1+alpha*m)/(2*r*b)
    G=Q(g*b-1+m,2*g*b)
    TT=(r*b-1+Q(m))/(2*b*(r+Q(h,L)))
    check(F==max(F,G,TT))
    print("PASS  n=6, r=b=3, h=1, g=2, s=4/5, a=%s, largest optimal m=%s, loss=%s, ratio=%s" %
          (aa,m,F,1+(aa-1)*F))

