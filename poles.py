"""Deterministic support probes on arbitrary simple red/blue graphs.
Vertices 0..n-1, edges (u,v,red_bit). A miss is conditional on the
certificate promise. Tests import spanplay.py for its graph generator.
"""
from itertools import product,combinations
from math import isqrt
from random import Random


def prime(n):
    p = n+1
    while any(p%a==0 for a in range(2,isqrt(p)+1)):
        p += 1
    return p


def pf(A,p):
    ans = 1
    V = list(range(len(A)))
    while V:
        a = V.pop(0)
        j = next((j for j,b in enumerate(V) if A[a][b]),None)
        if j is None:
            return 0
        b = V.pop(j)
        ans = ans*(-1)**j*A[a][b]%p
        inv = pow(A[a][b],-1,p)
        U = [v for v in V if A[a][v] or A[b][v]]
        for i,j in combinations(U,2):
            A[i][j] = (A[i][j]-inv*(A[a][i]*A[b][j]-A[a][j]*A[b][i]))%p
            A[j][i] = -A[i][j]%p
    return ans


def coeff(n,E,k,W,p):
    deg = min(n//2,sum(z for a,b,z in E))
    if k<0 or k>deg or n%2:
        return 0
    values = []
    for t in range(deg+1):
        A = [[0]*n for _ in range(n)]
        for (a,b,z),w in zip(E,W):
            i,j = sorted((a,b))
            A[i][j] = (A[i][j]+w*(t if z else 1))%p
            A[j][i] = -A[i][j]%p
        values.append(pf(A,p))
    ans = 0
    for i,val in enumerate(values):
        if not val:
            continue
        L,den = [1],1
        for j in range(deg+1):
            if j==i:
                continue
            den = den*(i-j)%p
            L = [(a-j*b)%p for a,b in zip([0]+L,L+[0])]
        ans += val*L[k]*pow(den,-1,p)
    return ans%p


def probes(m,d,p):
    for C in product(range(p),repeat=d+1):
        weights = []
        for a in range(m):
            y = 1
            for c in C:
                y = (a*y+c)%p
            if not y:
                break
            weights.append(pow(y,-1,p))
        else:
            yield weights


def hit(n,E,k,d):
    """Return (prime,weights) or None. Parameter d is pin depth."""
    if n%2 or k<0 or k>n//2:
        return None
    p = prime(max(2*len(E),n,2))
    for W in probes(len(E),d,p):
        if coeff(n,E,k,W,p):
            return p,W
    return None


def witness(n,E,k,result):
    p,W = result
    W = W.copy()
    free = set(range(n))
    while free:
        v = min(free)
        for i,(a,b,_) in enumerate(E):
            if not W[i] or v not in (a,b):
                continue
            trial = [w if j==i or (a not in e[:2] and b not in e[:2]) else 0
                     for j,(w,e) in enumerate(zip(W,E))]
            if coeff(n,E,k,trial,p):
                W = trial
                free -= {a,b}
                break
        else:
            raise AssertionError("no nonzero summand")
    return [e for e,w in zip(E,W) if w]


def test():
    from spanplay import build
    rng = Random(451)
    def direct(V,E,W,k):
        if not V:
            return int(k==0)
        a = V[0]
        ans = 0
        for (u,v,z),w in zip(E,W):
            if a in (u,v) and u+v-a in V:
                j = V.index(u+v-a)
                ans += (-1)**(j+1)*w*direct(V[1:j]+V[j+1:],E,W,k-z)
        return ans
    for _ in range(100):
        n = rng.choice([4,6,8])
        E = [(a,b,rng.randrange(2)) for a,b in combinations(range(n),2)
             if rng.randrange(4)]
        p = 101
        W = [rng.randrange(p) for e in E]
        for k in range(n//2+1):
            assert coeff(n,E,k,W,p)==direct(list(range(n)),E,W,k)%p
    for w,b,h in [(2,2,0),(2,2,1),(3,2,1)]:
        G = build(w,b,h)
        E = [(u,G.n+v,r) for u,v,r in G.edges()]
        rng.shuffle(E)
        n = 2*G.n
        assert not coeff(n,E,1,[1]*len(E),prime(max(n,2*len(E))))
        res = hit(n,E,1,2)
        assert res
        F = witness(n,E,1,res)
        assert sorted(v for e in F for v in e[:2])==list(range(n))
        assert sum(e[2] for e in F)==1
        print(n,len(E),"unit weights cancelled, witness verified")
    assert hit(4,[(0,1,0),(2,3,0)],1,0) is None
    print("100 random Pfaffian comparisons and negative case passed")


if __name__=="__main__":
    test()
