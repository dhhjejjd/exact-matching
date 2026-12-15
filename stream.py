"""Regression for stream.md. Tests histogram closure and the 2D TU case.
Python 3.10+, beside faces.py. No floating point.
"""
from itertools import combinations
from random import Random
from functools import lru_cache
from faces import match, parts


def hull(points):
    P = sorted(set(points))
    if len(P)<2:
        return P
    def side(it):
        H = []
        for x,y in it:
            while len(H)>1:
                (a,b),(c,d) = H[-2:]
                if (c-a)*(y-b)>(d-b)*(x-a):
                    break
                H.pop()
            H.append((x,y))
        return H
    return side(P)[:-1]+side(reversed(P))[:-1]


def run(a,b,blocks):
    E = tuple((4*i+x,4*i+y) for i in range(blocks)
              for x,y in combinations(range(4),2))
    F = list(match(list(range(4*blocks)),E))
    weights = [w for i in range(blocks)
               for w in [0,a if i%2==0 else b,a+b,0,0,0]]
    @lru_cache(None)
    def cost(M):
        return sum(w for i,w in enumerate(weights) if M>>i&1)
    @lru_cache(None)
    def hist(A,B):
        h = [0,0,0]
        for p,q in parts(A,B,E):
            t = cost(q)-cost(p)
            if t:
                h[(a,b,a+b).index(abs(t))] += 1 if t>0 else -1
        return tuple(h)
    @lru_cache(None)
    def vec(M):
        x,y,z = hist(F[0],M)
        return x+z,y+z
    def direct(M):
        # Independent sum of contributions of the selected K4 states.
        x = y = 0
        for i in range(blocks):
            if M>>(6*i+2)&1:
                x += 1
                y += 1
            elif M>>(6*i+1)&1:
                x += int(i%2==0)
                y += int(i%2==1)
        return x,y
    assert all(direct(M)==vec(M) and cost(M)==a*vec(M)[0]+b*vec(M)[1] for M in F)
    def close(S,rounds=None):
        D = {hist(F[0],M):M for M in S}
        steps = 0
        while rounds is None or steps<rounds:
            n = len(D)
            for A,B in combinations(list(D.values()),2):
                dp = {(0,0,0):A}
                for p,q in parts(A,B,E):
                    v = hist(A,A^p^q)
                    for x,m in list(dp.items()):
                        dp.setdefault(tuple(i+j for i,j in zip(x,v)),m^p^q)
                for M in dp.values():
                    D.setdefault(hist(F[0],M),M)
            steps += 1
            if len(D)==n:
                break
        return list(D.values())
    def compress(S):
        D = {vec(M):M for M in close(S)}
        seeds = [D[x] for x in hull(D)]
        assert len(seeds)<=6
        assert set(D)<={direct(M) for M in close(seeds,2)}
        return seeds
    seq = F[:]
    Random(73).shuffle(seq)
    def sig(M,N):
        x,y = vec(M)
        u,v = vec(N)
        return tuple((t>0)-(t<0) for t in (u-x,v-y,u-x-v+y))
    def prune(L):
        D = {vec(M):M for M in L}
        L = list(D.values())
        while True:
            for A,M,B in combinations(L,3):
                if sig(A,M)==sig(M,B):
                    L.remove(M)
                    break
            else:
                return L
    # Every tested triple must allow a single splice, including after
    # changing the endpoints to alternative witnesses of their values.
    groups0 = {}
    for M in F:
        groups0.setdefault(vec(M),[]).append(M)
    rng = Random(85)
    hits = 0
    for A,M,B in combinations(seq[:60],3):
        if sig(A,M)!=sig(M,B):
            continue
        X,Y = (rng.choice(groups0[vec(Z)]) for Z in (A,B))
        assert vec(M) in {direct(T) for T in close([X,Y],1)}
        hits += 1
    assert hits
    seeds0 = []
    for i in range(0,len(seq),13):
        seeds0 = prune(seeds0+seq[i:i+13])
    assert set(groups0)=={direct(M) for M in close(seeds0)}
    print('one-step tests, retained',hits,len(seeds0))
    groups = [compress(seq[i:i+9]) for i in range(0,len(seq),9)]
    while len(groups)>1:
        groups = [compress(sum(groups[i:i+2],[])) for i in range(0,len(groups),2)]
    out = close(groups[0],2)
    assert {direct(M) for M in out}=={direct(M) for M in F}
    print(a,b,len(F),len(groups[0]),len(set(map(vec,F))),len(set(map(cost,F))))


if __name__=='__main__':
    for pair in [(2,3),(1,7),(17,200)]:
        run(*pair,5)

