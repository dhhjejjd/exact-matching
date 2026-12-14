"""Finite checks of the cut packing in midcuts.md. Python 3, standard library."""
from collections import Counter
from itertools import combinations, permutations
from random import Random


def cycle(p,indices):
    for i,j in zip(indices,indices[1:]+indices[:1]):
        p[i]=j


def weight(p):
    return sum(i!=j for i,j in enumerate(p))


def incidence(*ps):
    return Counter((i,j) for p in ps for i,j in enumerate(p))


def test(s,h,rng):
    n,k = 12*s,6*s
    c = s//2
    assert c>=5*(h+1)
    # T_j = integer cost + rational row/column gauge + alpha*(w-k).
    den = 29
    W = [[[rng.randrange(-7,8) for j in range(n)] for i in range(n)] for _ in range(h)]
    for i in range(c):
        for j in range(c):
            W[0][i][j] = int(i<j)  # no zero digons
    rows = [[rng.randrange(den) for _ in range(n)] for _ in W]
    cols = [[rng.randrange(den) for _ in range(n)] for _ in W]
    alpha = [rng.randrange(1,den) for _ in W]
    def numer(p,t):
        return sum(den*W[t][i][j]+rows[t][i]+cols[t][j] for i,j in enumerate(p)) \
               -sum(rows[t])-sum(cols[t])+alpha[t]*(weight(p)-k)
    def arc(i,j,t):
        return den*(W[t][i][j]-W[t][i][i])+cols[t][j]-cols[t][i]+alpha[t]
    def total(seq,t):
        return sum(arc(i,j,t) for i,j in zip(seq,seq[1:]+seq[:1]))
    labels = {}
    for t in range(h):
        a = (total([0,1,2],t)-total([0,1],t))%den
        assert a==alpha[t]
        phi = [0]+[(arc(0,i,t)-a)%den for i in range(1,c)]
        for i,j in permutations(range(c),2):
            z,r = divmod(arc(i,j,t)-a+phi[i]-phi[j],den)
            assert not r
            labels[i,j] = labels.get((i,j),0)^((z%2)<<t)
    def zero(seq):
        mask = 0
        for i,j in zip(seq,seq[1:]+seq[:1]):
            mask ^= labels[i,j]
        return mask==0
    C = next(seq for length in range(2,c+1,2)
             for seq in permutations(range(c),length) if seq[0]==min(seq) and zero(seq))
    ell = len(C)
    assert ell>=4
    def make(on,S):
        p = list(range(n))
        if on:
            cycle(p,C)
        for i in range(2*s):
            j = c+3*i
            cycle(p,list(range(j,j+2+int(i in S))))
        cycle(p,list(range(c+6*s,c+7*s-ell//2)))
        assert sorted(p)==list(range(n))
        return p
    code = []
    for _ in range(500):
        S = set(rng.sample(range(2*s),s))
        if all(len(U^S)>=c for U in code):
            code.append(S)
        if len(code)==20:
            break
    assert len(code)>=10
    points = []
    for S in code:
        p,q = make(False,S),make(True,S)
        assert (weight(p),weight(q))==(k-ell//2,k+ell//2)
        assert all((numer(p,t)+numer(q,t))%(2*den)==0 for t in range(h))
        assert {i for i in range(n) if p[i]!=q[i]}==set(C)
        points.append((p,q))
    for (i,S),(j,U) in combinations(enumerate(code),2):
        D = S^U
        part = set(sorted(D)[:(len(D)+ell)//2])
        M,N = make(False,(S&U)|part),make(True,(S&U)|(D-part))
        assert weight(M)==weight(N)==k
        assert all(numer(P,t)%den==0 for P in (M,N) for t in range(h))
        assert incidence(*points[i],*points[j])==incidence(M,M,N,N)
    return n,h,ell,len(code)


if __name__=='__main__':
    rng = Random(143)
    for h in (1,2,3):
        print(test(10*(h+1),h,rng))

