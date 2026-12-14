from fractions import Fraction as F
from math import prod
import json

def mul_linear(q, a):
    # Ascending coefficients: multiply by s+a.
    out = [F(0)]*(len(q)+1)
    for j, v in enumerate(q):
        out[j] += a*v
        out[j+1] += v
    return out

def certificate():
    a = [F(14)] + [F(5,4)]*13 + [F(1)]
    alpha = [v-1 for v in a]
    z = [1/a[0]]
    for j in range(1,15):
        z.append(alpha[j-1]*z[-1]/a[j])
    assert sum(z)==1 and min(z)>0
    assert min(alpha[:-1])>0 and alpha[-1]==0
    t, eta = F(91,200), F(1,10**6)
    rho, eps = F(1,10**12), F(1,10**9)
    p = [t*eta*z[-1]/z[0]]
    p += [rho*z[-1]/z[j] for j in range(1,13)]
    p += [(1-t)*eta*z[-1]/z[13], F(1)]
    f = [1-j*eps for j in range(14)] + [eps]
    assert all(0<v<=1 for v in p) and f[0]==1
    assert all(f[j]>f[j+1]>0 for j in range(14))
    U = sum(g*w*v for g,w,v in zip(f,p,z))
    V = sum(w*v for w,v in zip(p,z))
    beta = V/U**2
    assert beta>0 and beta*U**2/V==1
    A = [v/2 for v in z]
    assert sum(A)==F(1,2) and min(A)>0
    assert beta*U**2/(2*V)-a[0]*A[0]==0
    assert all(alpha[j-1]*A[j-1]==a[j]*A[j]
               for j in range(1,15))
    c = [w*v/V*(2*g*V/U-1)
         for g,w,v in zip(f,p,z)]
    S = sum(c[j]*sum(1/v for v in a[:j+1])
            for j in range(15))
    assert sum(c)==1 and F(18,1000)<S<F(19,1000)
    # Scale s=4*lambda. Use the exact tail-sum recursion.
    rates = [4*v for v in a]
    q = [F(1)]
    pref = rates[0]
    for j in range(1,15):
        q = mul_linear(q, rates[j])
        q[0] += pref*sum(c[j:])
        pref *= rates[j]
    assert len(q)==15 and q[-1]==1 and min(q)>0
    assert q[0]==prod(rates)*S/4
    co = q[::-1]  # descending coefficients
    rows = [co[::2], co[1::2]+[F(0)]]
    for k in range(2,15):
        u,v = rows[-2:]
        assert v[0]!=0
        rows.append([(v[0]*u[j+1]-u[0]*v[j+1])/v[0]
                     for j in range(7)]+[F(0)])
    piv = [row[0] for row in rows]
    assert all(v!=0 for v in piv)
    signs = ''.join('+' if v>0 else '-' for v in piv)
    assert signs=='++++++++++++-++'
    assert sum(u!=v for u,v in zip(signs,signs[1:]))==2
    out = dict(Hprime=str(-S), beta=str(beta),
               mu='1/2', b='1', r='1', Pstar='1/2',
               routh_signs=signs, RHP_count=2)
    for key, vals in [('alpha',alpha), ('f',f), ('p',p),
                      ('z',z), ('Astar',A), ('c',c),
                      ('Qhat_descending',co), ('routh_pivots',piv)]:
        out[key] = [str(v) for v in vals]
    return out

if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
