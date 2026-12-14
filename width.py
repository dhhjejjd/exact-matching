"""Exact finite certificates for width.md. Python 3.10+, standard library."""
from fractions import Fraction as Q
from itertools import product
from math import gcd


def residual(a):
    # Symmetry about 1/2. No floating point or bound on statistic coefficients.
    return min(sum(Q(min(p*x%q,(-p*x)%q),q) for x in a)
               for q in set(a) for p in range(1,q//2+1))


def reachable(a):
    bits = 1
    for x in a:
        bits |= bits<<x
    return {k for k in range(sum(a)+1) if (bits>>k)&1}


def verify(a,hub):
    s = sum(a)
    k = s//2
    assert s%2==0 and k not in reachable(a)
    assert k not in {sum(x*t for x,t in zip(a,z)) for z in product(range(2),repeat=len(a))}
    bounds = []
    for j in range(-1,len(a) if hub else 0):
        b = [v for i,v in enumerate(a) if i!=j]
        assert gcd(*b)==1 and max(b)<=k<=sum(b)-max(b)
        # Centered inscribed cube in the residual slice.
        scale = 2*min(Q(k,sum(b)),1-Q(k,sum(b)))
        assert 2*scale>=1
        bounds.append(scale*residual(b))
    assert min(bounds)>=1
    print('vertices',2*(s+int(hub)),'target',k,'min scaled residual',min(bounds))


def fourier_check(a):
    # bit_length(L) > log_e(L) gives a conservative upper bound on C^2.
    n,s = len(a),sum(a)
    c2 = Q(n*(s+1).bit_length(),2)
    R = residual(a)
    assert R*R>4*c2
    lo = [k for k in range(s+1) if (2*k-s)**2*4*c2<s*s]
    assert set(lo)<=reachable(a)
    print('Fourier check',n,'switches, R',R,'guaranteed',min(lo),max(lo))


if __name__=='__main__':
    verify([9,10,16,17,22,28,42],False)
    verify([10,15,24,31,34,44,49,56,63,65,77],True)
    fourier_check([2,3]*600)

