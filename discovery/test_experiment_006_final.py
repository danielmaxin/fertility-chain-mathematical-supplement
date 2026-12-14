"""Experiment 006 completion: exact 4-stage and 32-stage stability certificates."""
import unittest
from fractions import Fraction as Q
from math import comb
import sympy as S


def routh_first_column(coeff):
    """Exact Routh array, leading coefficient first; rejects zero pivots."""
    n=len(coeff)-1
    width=(n+2)//2
    even=coeff[::2]; odd=coeff[1::2]
    table=[even+[Q(0)]*(width-len(even)),
           odd+[Q(0)]*(width-len(odd))]
    for row in range(2,n+1):
        a=table[-1][0]; b=table[-2][0]
        if a==0:
            raise AssertionError("zero Routh pivot at row %d"%row)
        nxt=[(a*table[-2][j+1]-b*table[-1][j+1])/a
             for j in range(width-1)]
        table.append(nxt+[Q(0)])
    return [row[0] for row in table]


class Experiment006Final(unittest.TestCase):
    def test_four_grade_hurwitz_identity(self):
        a,b,c,r,X,Y,Z=S.symbols('a b c r X Y Z')
        A=b+c+r+a*X
        B=b*c+b*r+c*r+a*(c+r)*X+a*b*Y
        C=b*c*r+a*c*r*X+a*b*r*Y+a*b*c*Z
        self.assertEqual(S.expand((A*B-C)-((A-r)*(B+r*r)-a*b*c*Z)),0)
        self.assertEqual(S.expand(C-a*b*c*r*(1/a+X/b+Y/c+Z/r)),0)

    def test_first_grade_lowpass_ratio_identity(self):
        z=S.symbols('z')
        a,b,c=S.symbols('a b c',positive=True)
        eta1=a/(a+z)
        eta2=eta1*b/(b+z)
        eta3=eta2*c/(c+z)
        K1=(1-eta1)/z
        K3=(1-eta3)/z
        rhs=1+a/(z+b)+a*b/((z+b)*(z+c))
        self.assertEqual(S.cancel(K3/K1-rhs),0)

    def test_noncooperative_example_outside_signed_small_gain(self):
        r=Q(1); al=[Q(1),Q(50)]
        f=[Q(1),Q(1,6),Q(1,10000)]
        p=[Q(1,50),Q(1),Q(1,2000)]
        z=[Q(1,2),Q(1,102),Q(25,51)]
        self.assertEqual(sum(z),1)
        U=sum(f[i]*p[i]*z[i] for i in range(3))
        V=sum(p[i]*z[i] for i in range(3))
        th=U/V; beta=V/U**2
        b=[beta*th*p[i]*(2*f[i]-th) for i in range(3)]
        self.assertTrue(b[0]>0 and all(x<0 for x in b[1:]))
        c=[b[i]*z[i] for i in range(3)]
        a=[Q(2),Q(51),Q(1)]
        slope=-sum(c[i]*sum(1/a[j] for j in range(i+1)) for i in range(3))
        w=[Q(1,2)*Q(1,2), Q(25,51)*(Q(1,2)+Q(1,51))]
        g=[b[0]-b[1],b[1]-b[2]]
        signed=sum(abs(g[i])*w[i] for i in range(2))
        self.assertLess(slope,0)
        self.assertGreater(signed,1)

    def test_exact_rational_32_grade_routh_certificate(self):
        n=32;eps=Q(1,10**12);q=Q(100,101)
        z=[q**i/101 for i in range(31)]+[q**31]
        f=[Q(1)-i*eps if i<21 else (33-i)*eps for i in range(n)]
        p=[eps]*n
        p[20]=q**10/Q(999)
        p[30]=Q(1)
        self.assertEqual(sum(z),1)
        self.assertTrue(all(f[i]>f[i+1]>0 for i in range(n-1)))
        self.assertTrue(all(0<t<=1 for t in p))
        U=sum(f[i]*p[i]*z[i] for i in range(n))
        V=sum(p[i]*z[i] for i in range(n))
        theta=U/V
        beta=V/U**2
        self.assertEqual(beta*U*U/V,1)
        cc=[p[i]*z[i]/V*(2*f[i]/theta-1) for i in range(n)]
        self.assertEqual(sum(cc),1)
        tau=[Q(i+1,101) for i in range(31)]+[Q(31,101)+1]
        Hprime=-sum(cc[i]*tau[i] for i in range(n))
        self.assertLess(Hprime,-Q(1,10))
        # numerator (1+s)^31(1+101s) -(1+101s)
        #         * sum_{i=1}^{31} c_i (1+s)^(31-i) - c_32.
        A=[Q(0)]*33  # ascending coefficients
        for j in range(32):
            A[j]+=comb(31,j)
            A[j+1]+=101*comb(31,j)
        for i in range(1,32):
            for j in range(32-i):
                val=cc[i-1]*comb(31-i,j)
                A[j]-=val
                A[j+1]-=101*val
        A[0]-=cc[-1]
        self.assertEqual(A[0],0)
        poly=A[1:][::-1]  # radial root divided out, degree 31
        self.assertEqual(len(poly),32)
        self.assertTrue(all(a>0 for a in poly))
        col=routh_first_column(poly)
        signs=[1 if z>0 else -1 for z in col]
        self.assertEqual(signs,[1]*30+[-1,1])
        self.assertEqual(sum(signs[i]!=signs[i-1] for i in range(1,len(signs))),2)

    def test_two_active_stage_limiting_polynomial(self):
        k,l=21,31;eps=Q(1,1000)
        # ideal: F(lambda)=1-(2-eps)x^k+(1-eps)x^l,
        # normalized x=1/(1+s), after removing radial zero
        arr=[Q(comb(l,j))-(2-eps)*Q(comb(l-k,j) if j<=l-k else 0)
             for j in range(l,0,-1)]
        col=routh_first_column(arr)
        signs=[1 if z>0 else -1 for z in col]
        self.assertEqual(signs,[1]*29+[-1,1])


if __name__=='__main__':
    unittest.main()
