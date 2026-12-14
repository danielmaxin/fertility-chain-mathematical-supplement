"""Experiment 007: exact 15-grade counterexample, independent of floating point."""
import unittest
from fractions import Fraction as F
from math import comb

def convolution(a,b):
    v=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            v[i+j]+=x*y
    return v

def power5(k):
    return [F(comb(k,j)*5**(k-j)) for j in range(k+1)]

def first_column(coeff):
    degree=len(coeff)-1
    width=(degree+2)//2
    t=[coeff[::2]+[F(0)]*(width-len(coeff[::2])),
       coeff[1::2]+[F(0)]*(width-len(coeff[1::2]))]
    for k in range(2,degree+1):
        a=t[-1][0]; b=t[-2][0]
        if a==0:
            raise ValueError("zero Routh pivot")
        t.append([(a*t[-2][j+1]-b*t[-1][j+1])/a
                  for j in range(width-1)]+[F(0)])
    return [row[0] for row in t]

def certificate():
    n=15
    t=F(91,200)
    eta=F(1,10**6)
    rho=F(1,10**12)
    eps=F(1,10**9)
    z=[F(1,14)]+[F(26,35)*F(1,5)**(i-2) for i in range(2,15)]+[F(13,14)*F(1,5)**13]
    p=[rho*z[-1]/v for v in z]
    p[0]=t*eta*z[-1]/z[0]
    p[13]=(1-t)*eta*z[-1]/z[13]
    p[14]=F(1)
    fert=[F(1)-i*eps for i in range(14)]+[eps]
    V=sum(p[i]*z[i] for i in range(n))
    U=sum(p[i]*z[i]*fert[i] for i in range(n))
    theta=U/V
    beta=V/U**2
    c=[p[i]*z[i]/V*(2*fert[i]/theta-1) for i in range(n)]
    tau=[F(1,14)+F(4,5)*min(i,13)+(F(1) if i==14 else F(0)) for i in range(n)]
    Hp=-sum(c[i]*tau[i] for i in range(n))
    numerator=convolution(convolution([F(56),F(1)],power5(13)),[F(4),F(1)])
    for i in range(1,15):
        term=convolution(power5(14-i),[F(4),F(1)])
        for j,w in enumerate(term):
            numerator[j]-=c[i-1]*56*5**(i-1)*w
    numerator[0]-=c[14]*224*5**13
    coeff=numerator[1:][::-1]
    return z,p,fert,U,V,beta,c,Hp,numerator,coeff

class Experiment007Exact(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.z,cls.p,cls.fert,cls.U,cls.V,cls.beta,cls.c,cls.Hp,cls.N,cls.coeff=certificate()

    def test_physical_parameters_and_equilibrium(self):
        self.assertEqual(sum(self.z),1)
        self.assertTrue(all(0<x<=1 for x in self.p))
        self.assertTrue(all(self.fert[i]>self.fert[i+1]>0 for i in range(14)))
        self.assertEqual(self.fert[0],1)
        self.assertEqual(self.beta*self.U**2/self.V,1)
        self.assertEqual(sum(self.c),1)

    def test_downward_scalar_slope(self):
        self.assertLess(self.Hp,-F(1,100))

    def test_exact_routh_two_complex_unstable_roots(self):
        self.assertEqual(self.N[0],0)
        self.assertEqual(len(self.coeff),15)
        self.assertTrue(all(a>0 for a in self.coeff))
        column=first_column(self.coeff)
        signs=[1 if x>0 else -1 for x in column]
        self.assertEqual(signs,[1]*12+[-1,1,1])
        self.assertEqual(sum(signs[i]!=signs[i-1] for i in range(1,len(signs))),2)
        # With all positive coefficients there is no positive real root.
        # With precisely two RHP roots they are a conjugate pair.

if __name__=='__main__':
    unittest.main()
