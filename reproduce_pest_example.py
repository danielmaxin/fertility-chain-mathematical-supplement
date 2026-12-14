"""Reproduce the article's illustrative numerical pest-control example."""
import csv,json,re
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
OUT=Path(__file__).resolve().parent
f=np.array([1.,.7,.4])
def z(r,a):
    return np.array([r/(r+a), a*r/(r+a)**2, a*a/(r+a)**2])
def eq(a):
    r=brentq(lambda r:2*(f@z(r,a))**2-r,.2,2.)
    zz=z(r,a); P=(r-.2)/.01; S1,S2=zz[0],sum(zz[:2])
    g=1.2*(f@zz)
    J=np.array([[g*(1-S1)-r-a,g*(1-S1)],
                [g*(1-S2)+a,g*(1-S2)-r-a]])
    assert np.trace(J)<0 and np.linalg.det(J)>0
    return dict(a=a,r=r,z=zz.tolist(),P=P,q=float(f@zz),
                trace=float(np.trace(J)),det=float(np.linalg.det(J)),
                eigenvalues=[dict(real=float(v.real),imag=float(v.imag))
                             for v in np.linalg.eigvals(J)],radial=-(r-.2))
baseline,intervention=eq(.05),eq(1.)
assert abs(baseline['P']-176.9673)<.0001
assert abs(intervention['P']-113.2499)<.0001
def rhs(t,A):
    P=sum(A); birth=2*(f@A)**2/P; r=.2+.01*P
    return np.array([birth-(r+1)*A[0],A[0]-(r+1)*A[1],A[1]-r*A[2]])
times=np.linspace(0,12,97)
sol=solve_ivp(rhs,(0,12),baseline['P']*np.array(baseline['z']),
              t_eval=times,method='DOP853',rtol=1e-11,atol=1e-12)
assert sol.success
with (OUT/'pest_trajectory.csv').open('w',newline='') as out:
    w=csv.writer(out); w.writerow(['time','P','A1','A2','A3'])
    for tm,vals in zip(sol.t,sol.y.T): w.writerow([tm,sum(vals),*vals])
# Check the printed trajectory when the matching manuscript is available.
source=OUT/'Fertility_chain_v10.tex'
if source.exists():
    block=source.read_text().split(
        r'\addplot[black,very thick] coordinates {',1)[1].split('};',1)[0]
    points=np.array([(float(x),float(y)) for x,y in
                     re.findall(r'\(([-\d.]+),([-\d.]+)\)',block)])
    assert len(points)==len(times) and np.allclose(points[:,0],times)
    assert np.max(np.abs(points[:,1]-sol.y.sum(axis=0)))<6e-6
# Also reproduce the unequal-participation two-grade contrast.
def two(a):
    def H(r):
        zz=np.array([r/(r+a),a/(r+a)])
        pp=np.array([.1,1.]); ff=np.array([1.,.8])
        return 2*(zz@(pp*ff))**2/(zz@pp)-r
    r=brentq(H,.05,2.)
    return (r-.05)/.01
data=dict(baseline=baseline,intervention=intervention,
          reduction_percent=100*(1-intervention['P']/baseline['P']),
          unequal_participation_contrast=[two(.001),two(100)],
          numerical_settings=dict(method='DOP853',rtol=1e-11,atol=1e-12))
(OUT/'pest_example.json').write_text(json.dumps(data,indent=2)+"\n")
print("Illustrative numerical example reproduced.")
