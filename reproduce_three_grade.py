"""Numerical coordinates for the Section 10 figure; exact roots are certified separately."""
import csv
from pathlib import Path
import numpy as np
import sympy as s
OUT = Path(__file__).resolve().parent
r = s.symbols('r')
a, b = s.Rational(1,20), s.Rational(1,10**8)
D = (r+a)*(r+b)
Z = [r*(r+b), a*r, a*b]
p = [s.Rational(7,10), s.Rational(2,5), s.Rational(9,10)]
f = [s.Integer(1), s.Rational(1,400), s.Rational(1,10**16)]
Phi = sum(x*y*z for x,y,z in zip(p,f,Z))
Omega = sum(x*z for x,z in zip(p,Z))
Psi = s.Poly(Phi**2-r*D*Omega,r,domain=s.QQ)
# Rational isolating intervals, then numerical approximations.
roots = Psi.intervals(eps=s.Rational(1,10**75))
positive = [(lo,hi) for (lo,hi),m in roots if lo>0 and m==1]
assert len(positive)==5
with (OUT/'three_grade_roots.csv').open('w',newline='') as out:
    w=csv.writer(out); w.writerow(['r','log10_r','classification'])
    for j,(lo,hi) in enumerate(positive):
        rr=s.N((lo+hi)/2,30)
        w.writerow([str(rr),str(s.N(s.log(rr,10),16)), 'sink' if j%2==0 else 'unstable'])
centers=[float(s.log((lo+hi)/2,10)) for lo,hi in positive]
t=np.unique(np.concatenate([np.linspace(-34.5,1,751)]+[np.linspace(c-.25,c+.25,101) for c in centers]))
def curve(t):
    rates=10**t
    z=np.array([rates/(rates+0.05),0.05*rates/((rates+0.05)*(rates+1e-8)),0.05e-8/((rates+0.05)*(rates+1e-8))])
    u=np.array([float(x*y) for x,y in zip(p,f)])@z
    v=np.array([float(x) for x in p])@z
    recruitment=u*u/v
    return (recruitment-rates)/(recruitment+rates)
residual=curve(t)
with (OUT/'three_grade_curve.csv').open('w',newline='') as out:
    w=csv.writer(out); w.writerow(['log10_r','normalized_residual']); w.writerows(zip(t,residual))
# If the matching manuscript is supplied, compare all embedded plotted coordinates.
source=OUT/'Fertility_chain_v10.tex'
if source.exists():
    import re
    block=source.read_text().split(r'\addplot[black,very thick] coordinates {')[-1].split('};',1)[0]
    points=np.array([(float(x),float(y)) for x,y in re.findall(r'\(([-\d.]+),([-\d.]+)\)',block)])
    assert len(points)>0 and np.max(np.abs(points[:,1]-curve(points[:,0])))<1e-7
    marks=re.findall(r'\\addplot\[only marks[^\n]*coordinates \{\(([-\d.]+),0\)\};',source.read_text())
    # Original figure markers were computed using rounded root approximations.
    # The largest difference from the exact-root logarithms is below 3e-6.
    assert len(marks)==5 and np.max(np.abs(np.array([float(v) for v in marks])-centers))<3e-6
print('Three-grade numerical figure data generated.')
