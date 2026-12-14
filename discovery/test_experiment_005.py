"""Exact certificates for Experiment 005."""
import unittest
from fractions import Fraction as Q
import sympy as S
import math

class Experiment005Tests(unittest.TestCase):
    def test_rational_admissible_downward_and_rouche(self):
        n=61;eps=Q(1,10**8);q=Q(100,101)
        z=[Q(1,101)*q**i for i in range(60)]+[q**60]
        p=[eps for _ in range(n)];p[39]=q**20/3;p[59]=Q(1)
        f=[Q(1)-i*eps if i<40 else (61-i)*eps for i in range(n)]
        self.assertTrue(all(0<f[i+1]<f[i] for i in range(n-1)))
        self.assertTrue(all(0<v<=1 for v in p))
        self.assertEqual(sum(z),1)
        V=sum(z[i]*p[i] for i in range(n))
        U=sum(z[i]*p[i]*f[i] for i in range(n))
        T=U/V;beta=V/U**2
        self.assertEqual(beta*U**2/V,1)
        c=[z[i]*p[i]/V*(2*f[i]/T-1) for i in range(n)]
        self.assertEqual(sum(c),1)
        c0=[Q(0) for _ in range(n)]
        c0[39]=Q(7,4);c0[59]=-Q(3,4)
        self.assertLess(sum(abs(c[i]-c0[i]) for i in range(n)),Q(1,1000))
        self.assertGreater(z[59],Q(1,200))
        self.assertLess(Q(2880)*eps,Q(1,1000))
        tau=[Q(i+1,101) for i in range(60)]+[Q(60,101)+1]
        self.assertGreater(sum(c[i]*tau[i] for i in range(n)),Q(1,5))
        self.assertLess(Q(51,50)**20,Q(3,2))
        self.assertGreater(Q(51,50)*Q(79,80),1)
        self.assertGreater(Q(2,3)**41,Q(2,5)**20)
        low=Q(1,10)*Q(100,101)*Q(2,5)-Q(1,200)*Q(5615,10201)
        self.assertEqual(low,Q(15037,408040))
        self.assertGreater(low,Q(1,1000))

    def test_limit_factorization(self):
        y=S.symbols('y')
        poly=3*y**3-7*y**2+4
        self.assertEqual(S.factor(poly),(y-1)*(3*y+2)*(y-2))
        self.assertEqual(S.diff(poly,y).subs(y,-S.Rational(2,3)),S.Rational(40,3))

    def test_spectral_crossing(self):
        t,d=S.symbols('t d',positive=True)
        F=(1-d)*t*t+t-1
        dt=t**2/(1+2*(1-d)*t)
        self.assertEqual(S.factor(S.diff(F,t)*dt+S.diff(F,d)),0)
        tc=math.cos(math.pi/20)**20
        dc=1-(1-tc)/tc**2
        self.assertTrue(0<dc<1)
        self.assertTrue(.6<dc<.7)

if __name__=='__main__':
    unittest.main()
