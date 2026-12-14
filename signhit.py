"""Exact red-count support by quadratic sign filtering. Standard library.
Input simple edges (u,v,red_bit), vertices 0..n-1. Small-instance checks
use unsigned vertex deletion. This code does not require a surface embedding.
"""
from fractions import Fraction
from itertools import combinations, product
from random import Random


def bit(x):
    return x.bit_count() & 1


def affine(n,E,k):
    """Eliminate degree and red parity equations over F2."""
    red = sum(z<<i for i,(_,_,z) in enumerate(E))
    rows = [(sum(1<<i for i,(a,b,_) in enumerate(E) if v in (a,b)),1)
            for v in range(n)]+[(red,k&1)]
    piv = {}
    for a,b in rows:
        while a:
            j = a.bit_length()-1
            if j not in piv:
                piv[j] = a,b
                break
            c,d = piv[j]
            a,b = a^c,b^d
        else:
            if b:
                return None
    def extend(x):
        for j,(a,b) in sorted(piv.items()):
            x |= (bit(a&x)^b)<<j
        return x
    free = [1<<i for i in range(len(E)) if i not in piv]
    zero = extend(0)
    return zero,free,[extend(u)^zero for u in free],red


def certificate(n,E,k,twist):
    data = affine(n,E,k)
    if data is None:
        return None
    x0,U,V,red = data
    intervals = [sorted((a,b)) for a,b,z in E]
    cross = [(1<<i)|(1<<j) for (i,(a,b)),(j,(c,d)) in
             combinations(enumerate(intervals),2) if a<c<b<d or c<a<d<b]
    def Q(x):
        return (sum((x&mask)==mask for mask in cross)
                +twist*(((red&x).bit_count()//2)^(k//2)))&1
    const = Q(x0)
    f = [Q(x0^v) for v in V]
    rows = [0]*len(V)
    for i,j in combinations(range(len(V)),2):
        if Q(x0^V[i]^V[j])^f[i]^f[j]^const:
            rows[i] |= U[j]
            rows[j] |= U[i]
    pairs = []
    while any(rows):
        i = next(t for t,a in enumerate(rows) if a)
        j = next(t for t,u in enumerate(U) if rows[i]&u)
        a,b = rows[i],rows[j]
        pairs.append((a,b))
        for t,u in enumerate(U):
            if a&u:
                rows[t] ^= b
            if b&u:
                rows[t] ^= a
    linear = sum(u for u,y in zip(U,f)
                 if (y^const^sum(bool(a&b&u) for a,b in pairs))&1)
    return const,linear,pairs


def pfaffian(A):
    """Skew Gaussian elimination with exact pivots; upper triangle stored."""
    n = len(A)
    V = list(range(n))
    ans = Fraction(1)
    def get(i,j):
        return A[i][j] if i<j else -A[j][i]
    while V:
        u = V.pop(0)
        j = next((j for j,v in enumerate(V) if get(u,v)),None)
        if j is None:
            return 0
        v = V.pop(j)
        p = Fraction(get(u,v))
        ans *= (-1)**j*p
        for a,b in combinations(V,2):
            A[a][b] -= (get(u,a)*get(v,b)-get(u,b)*get(v,a))/p
    assert ans.denominator==1
    return int(ans)


def score(n,E,k):
    if k<0 or k>n//2 or n%2:
        return 0
    options = [certificate(n,E,k,t) for t in (0,1)]
    if options[0] is None:
        return 0
    const,linear,pairs = min(options,key=lambda c:len(c[2]))
    base = 1<<(len(E)+2)
    ans = 0
    for choice in product((0,1,2),repeat=len(pairs)):
        mask = linear
        for c,(a,b) in zip(choice,pairs):
            mask ^= (0,a,b)[c]
        A = [[0]*n for _ in range(n)]
        for i,(u,v,z) in enumerate(E):
            u,v = sorted((u,v))
            A[u][v] += (-1 if mask>>i&1 else 1)*base**z
        value = pfaffian(A)
        for _ in range(k+1):
            digit = (value+base//2)%base-base//2
            value = (value-digit)//base
        ans += digit
    ans *= (-1)**const
    assert ans>=0
    return ans


def test():
    rng = Random(218)
    cases = wins = 0
    for n in (4,6,8):
        for _ in range(40):
            E = [(v,u,rng.randrange(2)) for u,v in combinations(range(n),2)
                 if rng.random()<.5]
            def visit(V,F):
                if not V:
                    yield F
                    return
                u = min(V)
                for i,(a,b,z) in enumerate(E):
                    if u in (a,b) and a in V and b in V:
                        yield from visit(V-{a,b},F|(1<<i))
            matchings = list(visit(set(range(n)),0))
            for k in range(n//2+1):
                C = [certificate(n,E,k,t) for t in (0,1)]
                if C[0] is not None:
                    wins += len(C[1][2])<len(C[0][2])
                have = score(n,E,k)
                want = 0
                for F in matchings:
                    if sum(z for i,(_,_,z) in enumerate(E) if F>>i&1)!=k:
                        continue
                    c,l,pairs = min(C,key=lambda c:len(c[2]))
                    want += 3**sum(not (bit(a&F) or bit(b&F)) for a,b in pairs)
                assert have==want
                cases += 1
    print(cases,"exact score checks,",wins,"strict rank improvements")
    # Two matchings of K4 with opposite signs cancel at the same red count.
    E = [(0,1,1),(2,3,0),(0,2,1),(1,3,0)]
    assert score(4,E,1)>0
    for g in (1,2):
        m = 4**g
        best = 0
        for S in combinations(range(m),3**g-1):
            counts = [0]*m
            for a,b in combinations(S,2):
                counts[a^b] += 1
            best = max(best,len(S)-max(counts))
        assert best<2*3**(g-1)
        print("projection obstruction verified for",3**g-1,"frequencies")


if __name__=="__main__":
    test()
