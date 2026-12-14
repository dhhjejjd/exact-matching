"""Exact finite checks for hexagon.md. Python 3.10+, beside faces.py."""
from itertools import combinations, product
from random import Random
from math import gcd
from faces import parts, match


def verify(E,F,w,a,b):
    E = tuple(E)
    label = {a:(1,0),b:(0,1),a+b:(1,1),0:(0,0)}
    def steps(M,N):
        for p,q in parts(M,N,E):
            d = w[M^p^q]-w[M]
            if abs(d) not in label:
                raise ValueError('promise')
            x,y = label[abs(d)]
            yield (x,y,p^q) if d>=0 else (-x,-y,p^q)
    A,B = min(F,key=w.get),max(F,key=w.get)
    for M,N in combinations(F,2):
        list(steps(M,N))
    V = {}
    for M in F:
        t = list(steps(A,M))
        V[M] = sum(x for x,y,c in t),sum(y for x,y,c in t)
    for M,N in combinations(F,2):
        for x,y,c in steps(M,N):
            assert V[M^c]==(V[M][0]+x,V[M][1]+y)
    X,Y = V[B]
    P = max(F,key=lambda m:V[m][0]-V[m][1])
    Q = min(F,key=lambda m:V[m][0]-V[m][1])
    p = V[P][0]-V[P][1]
    q = V[Q][1]-V[Q][0]
    expected = {(x,y) for x in range(X+1) for y in range(Y+1) if -q<=x-y<=p}
    assert set(V.values())==expected
    lim = (a+b)//gcd(a,b)-1
    clipped = {(x,y) for x,y in expected if min(X-Y,0)-lim <= x-y <= max(X-Y,0)+lim}
    assert {a*x+b*y for x,y in clipped}=={a*x+b*y for x,y in expected}
    for x,y in expected:
        axis = (1,0) if x>=y else (0,1)
        C = P if x>=y else Q
        M = A
        for c in [c for i,j,c in steps(A,C) if (i,j)==axis][:abs(x-y)]:
            M ^= c
        t = list(steps(M,B))
        diag = [c for i,j,c in t if i==j==1]
        horizontal = [c for i,j,c in t if i==1 and j==0]
        vertical = [c for i,j,c in t if i==0 and j==1]
        for c in (diag+[u^v for u,v in zip(horizontal,vertical)])[:min(x,y)]:
            M ^= c
        assert V[M]==(x,y) and w[M]==w[A]+a*x+b*y
    # Check that either short endpoint selects each difference extremum.
    corners = [(j,0,1,j) if X<=Y else (X,Y-j,-1,j)
               for j in range(p-max(X-Y,0)+1)]
    corners += [(0,j,1,j) if Y<=X else (X-j,Y,-1,j)
                for j in range(q-max(Y-X,0)+1)]
    for x,y,sign,h in corners:
        M = next(M for M in F if V[M]==(x,y))
        H = F
        for _ in range(h):
            best = min(sign*w[N] for N in H)
            if best==sign*w[M]:
                break
            bits = [1<<j for j in range(len(E)) if M>>j&1]
            pin = next(i|j for i,j in product(bits,repeat=2)
                       if all(N&(i|j)!=(i|j) for N in H if sign*w[N]==best))
            H = [N for N in H if N&pin==pin]
        assert V[min(H,key=lambda m:sign*w[m])]==(x,y)
    return len(expected)


if __name__=='__main__':
    rng = Random(2)
    count = multi = 0
    for _ in range(3000):
        E = [e for e in combinations(range(8),2) if rng.random()<.49]
        F = list(match(list(range(8)),E))
        if not 2<=len(F)<=24:
            continue
        R = rng.getrandbits(len(E))
        try:
            k = verify(E,F,{M:(M&R).bit_count() for M in F},1,3)
        except ValueError as exc:
            assert str(exc)=='promise'
            continue
        count += 1
        multi += k>=3
    print('accepted, at least three projected points',count,multi)
    # Three disjoint K4 blocks, with both triangle orientations.
    E = [(u+o,v+o) for o in (0,4,8) for u,v in combinations(range(4),2)]
    F = list(match(list(range(12)),E))
    for a,b in [(1,3),(2,3),(1,101),(17,200)]:
        weights = [0,a,a+b,0,0,0]+[0,b,a+b,0,0,0]+[0,a,b+a,0,0,0]
        w = {M:sum(z for j,z in enumerate(weights) if M>>j&1) for M in F}
        print(a,b,verify(E,F,w,a,b))

    # A long horizontal run exercises the scalar cutoff.
    E = [(u+o,v+o) for o in range(0,24,4) for u,v in combinations(range(4),2)]
    F = list(match(list(range(24)),E))
    # Retain two opposite pairings per square to keep the flip test small.
    F = [M for M in F if all(not (M>>(6*i+2)&1) for i in range(6))]
    w = {M:sum((1 if i<5 else 3) for i in range(6) if M>>(6*i+1)&1) for M in F}
    assert verify(E,F,w,1,3)==12

