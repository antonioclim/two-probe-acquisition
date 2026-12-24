"""Exact identities used in the shorter weighted proof. Python and SymPy."""
from fractions import Fraction as Q
import sympy as S
def check(t):
    if not t:
        raise ArithmeticError(t)
def zero(d):
    check(S.cancel(d)==0)
m,u,beta,j,P,PA,DA,DB,b,v=S.symbols('m u beta j P PA DA DB b v')
k=1-beta
old=beta*P-(DA+DB)+((j-1)*DA+(j-2)*DB)/k-(j-1)*k*PA+j*DB
A=(j-1)/k-1
B=(j-2)/k+(j-1)*beta
new=(beta-(j-1)*k**2)*P+A*DA+B*DB
zero(new-old-(j-1)*k*(PA-k*P-DB))
zero(B-A-(1-1/k+(j-1)*beta))
zero((j-1)*(1/k+beta)-1-B-(1/k-1))
zero((j-1)*(1/k+beta)-1-A-(j-1)*beta)
check(Q(1,4)*(Q(4,3)+Q(1,4))-Q(3,4)**2==-Q(1,6))
check(Q(1,4)*2-Q(3,4)**2==-Q(1,16))
print('PASS  uniform odd step through beta=1/4')
D=u/(1-2*u)
U=1+u
f=lambda z:z*(1-beta*(1-z))
fu=m*(1-2*u-u*u-U*beta*(1-m))
check(1-2*Q(1,8)-Q(1,8)**2-Q(9,8)*Q(1,4)==Q(29,64))
check(4*Q(29,64)>Q(11,8))
zero(m*(2-(U+b)*(U+v))-(fu-b*m*(U+v))-m*U*(beta*(1-m)-v))
zero((1-D/m)*f(m)-f(m-D)-beta*D*(m-D))
zero((1+D)*fu-(1-D/m)*f(m)-D*((1-m)*(1-beta-2*beta*m)+u*m*(1+u+beta*(1-m))))
print('PASS  absorption and direct shift identities')
