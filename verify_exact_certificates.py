"""Reproduce the exact certificates for the referee-revised article."""
import json
from pathlib import Path
from fractions import Fraction as F
from math import prod
import sympy as s
from verify_witness import certificate
from verify_ordered_filter import D0,D1,delta

OUT=Path(__file__).resolve().parent
def save(name,data):
    (OUT/name).write_text(json.dumps(data,indent=2)+"\n")

def variations(vals):
    signs=[s.sign(v) for v in vals if v!=0]
    return sum(u!=v for u,v in zip(signs,signs[1:]))

def sturm_data(poly,left):
    seq=poly.sturm()
    lv=variations([p.eval(left) for p in seq])
    rv=variations([p.LC() for p in seq])
    return dict(left_variations=int(lv),infinity_variations=int(rv),
                roots=int(lv-rv),endpoint_value=str(poly.eval(left)))

z=s.symbols('z')
sturm={}
for name,coef in [('D0',D0),('D1',D1)]:
    p=s.Poly.from_list(list(reversed(coef)),z,domain=s.QQ)
    d=sturm_data(p,s.Rational(1,6))
    assert p.degree()==24 and d['roots']==0
    assert d['left_variations']==d['infinity_variations']==9
    assert p.eval(s.Rational(1,6))>0
    d['coefficients_ascending']=[str(v) for v in coef]
    d['scaled_endpoint_value']=str(6**24*p.eval(s.Rational(1,6)))
    sturm[name]=d
save('ordered_filter_certificate.json',
     dict(polynomials=sturm,ordering_difference=str(delta)))

data=certificate()
a=[s.Rational(v) for v in data['alpha']]
p=s.Matrix([s.Rational(v) for v in data['p']])
f=s.Matrix([s.Rational(v) for v in data['f']])
A=s.Matrix([s.Rational(v) for v in data['Astar']])
beta=s.Rational(data['beta'])
T=s.diag(*[-v for v in a])
for j in range(1,15): T[j,j-1]=a[j-1]
u=s.Matrix(s.symbols('u0:15'))
one=s.ones(15,1); e1=s.eye(15)[:,0]
M=p.dot(u); U=p.multiply_elementwise(f).dot(u)
birth=beta*U**2/M
ode=T*u+e1*birth-(s.Rational(1,2)+one.dot(u))*u
subs=dict(zip(u,A))
assert ode.subs(subs)==s.zeros(15,1)
J=ode.jacobian(u).subs(subs)
x=s.symbols('x')
qhat=s.Poly.from_list([s.Rational(v) for v in data['Qhat_descending']],x)
q=s.Poly(qhat.as_expr().subs(x,4*x)/4**14,x)
expected=s.Poly((x+s.Rational(1,2))*q.as_expr(),x)
actual=s.Poly(J.charpoly(x).as_expr(),x)
assert actual==expected
v=(s.eye(15)-T).inv()*e1
vp=-(s.eye(15)-T).inv()*v
g=s.Matrix([s.diff(birth,ui).subs(subs) for ui in u])
assert g.dot(v+vp)-1==s.Rational(data['Hprime'])
c=[s.Rational(v) for v in data['c']]
N=(x+56)*(x+5)**13*(x+4)-56*(x+4)*sum(
    c[j]*5**j*(x+5)**(13-j) for j in range(14))-224*c[14]*5**13
assert s.expand(N-x*qhat.as_expr())==0
data['full_Jacobian_charpoly_descending']=[str(v) for v in actual.all_coeffs()]
data['full_Jacobian_factorization_verified']=True
data['direct_slope_verified']=True
data['printed_scaled_numerator_verified']=True
save('exact_15_certificate.json',data)

r=s.symbols('r')
aa=s.Rational(1,20); bb=s.Rational(1,10**8)
D=(r+aa)*(r+bb)
Z=[r*(r+bb),aa*r,aa*bb] # D times each stage fraction
pp=[s.Rational(7,10),s.Rational(2,5),s.Rational(9,10)]
ff=[s.Integer(1),s.Rational(1,400),s.Rational(1,10**16)]
Phi=sum(g*w*v for g,w,v in zip(ff,pp,Z))
Omega=sum(w*v for w,v in zip(pp,Z))
psi=s.Poly(Phi**2-r*D*Omega,r,domain=s.QQ)
brackets=[(s.Rational(1,10**33),s.Rational(1,10**32)),
          (s.Rational(1,10**11),s.Rational(1,10**10)),
          (s.Rational(2,10**6),s.Rational(3,10**6)),
          (s.Rational(2,10**3),s.Rational(3,10**3)),
          (s.Rational(3,5),s.Rational(7,10))]
checks=[]
for j,(l,h) in enumerate(brackets):
    sl,sh=s.sign(psi.eval(l)),s.sign(psi.eval(h))
    assert sl==(-1)**j and sh==-sl and l>s.Rational(1,10**100)
    assert psi.count_roots(l,h)==1
    checks.append(dict(left=str(l),right=str(h),left_sign=int(sl),
                       right_sign=int(sh),root_count=1))
sd=sturm_data(psi,0)
assert psi.degree()==5 and sd['roots']==5
save('exact_3_certificate.json',dict(degree=5,sturm=sd,
     brackets=checks,coefficients_descending=[str(v) for v in psi.all_coeffs()]))
print("All exact witness, full Jacobian, direct slope, Sturm and 3-grade checks passed.")
