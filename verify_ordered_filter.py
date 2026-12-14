from math import comb

def add(a, b):
    c = [0] * max(len(a), len(b))
    for j, v in enumerate(a): c[j] += v
    for j, v in enumerate(b): c[j] += v
    return c

def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for j, v in enumerate(a):
        for k, w in enumerate(b): c[j+k] += v*w
    return c

def scale(a, k): return [k*v for v in a]
def sub(a, b): return add(a, scale(b, -1))
def shift(a): return [0] + a

R = [comb(12, j) for j in range(13)]
X = [(-1)**j*comb(12, 2*j) for j in range(7)]
Y = [(-1)**j*comb(12, 2*j+1) for j in range(6)]
T = sub(R, scale(shift(Y), 12))
D0 = sub(scale(mul(R, T), 4),
         scale(shift(mul(X, X)), 144))
V = sub(Y, scale(X, 12))
D1 = sub(scale(mul(sub(R, X), sub(T, scale(X, 2))), 4),
         shift(mul(V, V)))

def certificate(b):
    N = 24
    assert len(b) == N+1
    low = [
        sum(b[j]*6**(N-j)*
            sum(comb(j,l)*3**l*comb(N-j,k-l)
                for l in range(max(0,k-N+j),min(j,k)+1))
            for j in range(N+1))
        for k in range(N+1)]
    high = [
        sum(b[j]*2**(N-j)*comb(j,k)
            for j in range(k,N+1))
        for k in range(N+1)]
    assert all(v > 0 for v in low+high)
    return min(low), min(high)

assert certificate(D0) == (2249632604836637081860, 4)
assert certificate(D1) == (2330396107369604347396, 4)

# Exact sharpness: all quantities remain rational.
from fractions import Fraction as F

def ratio(xs):
    A, E, U = F(1), F(0), F(0)
    for x in xs:
        A, E = (A-x*E)/(1+x*x), (E+x*A)/(1+x*x)
        U += x
    return (U-E)/(1-A)

prefix = [F(99,175)]*13
delta = ratio(prefix+[F(4,7)])-ratio(prefix)
assert delta < 0
print("Exact ordering difference:", delta)
