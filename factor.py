"""Finite tests for factor.md. Run beside faces.py with Python 3.10+."""
from itertools import combinations, product
from math import gcd, prod
from random import Random
from faces import match, parts


def check(E, F, R):
    E = tuple(E)
    w = {M:(M&R).bit_count() for M in F}
    A, B = min(F,key=w.get), max(F,key=w.get)
    group = list(range(len(E)+1))
    # Use all adjacent triples, a safe coarsening of the face rule.
    tri = 0
    for U,V,W in combinations(F,3):
        a,b,c = sorted([w[U],w[V],w[W]])
        if a<b<c and all(len(parts(x,y,E))==1 for x,y in [(U,V),(V,W),(U,W)]):
            J = {group[b-a],group[c-b],group[c-a]}
            group = [min(J) if i in J else i for i in group]
            tri += 1
    def steps(M,N):
        for p,q in parts(M,N,E):
            d = (q&R).bit_count()-(p&R).bit_count()
            if d:
                yield group[abs(d)],d,p|q
    classes = sorted({i for M in F for i,d,C in steps(A,M)})
    if len(classes)<2:
        return (1,0,0,0)
    def coord(M,i):
        return sum(d for j,d,C in steps(A,M) if i==j)
    X = {M:tuple(coord(M,i) for i in classes) for M in F}
    S = [set(col) for col in zip(*X.values())]
    assert len(set(X.values()))==prod(map(len,S))
    for M,N in product(F,repeat=2):
        for t,i in enumerate(classes):
            Y = M
            for j,d,C in steps(M,N):
                if j==i:
                    Y ^= C
            assert X[Y]==X[M][:t]+(X[N][t],)+X[M][t+1:]
    probes = 0
    for base,sgn in [(A,1),(B,-1)]:
        for t,i in enumerate(classes):
            scale = gcd(*(d for d in range(1,len(group)) if group[d]==i))
            # Initial pins agreeing with the appropriate extremum.
            for pins in [0]+[1<<j for j in range(len(E)) if base>>j&1]:
                H = [M for M in F if M&pins==pins]
                for value in {X[M][t] for M in H}:
                    h = sgn*(value-X[base][t])//scale
                    target = w[base]+sgn*h*scale
                    M = next(M for M in H if X[M][t]==value and w[M]==target)
                    L = H
                    for _ in range(h):
                        opt = min(sgn*w[N] for N in L)
                        if opt==sgn*target:
                            break
                        bits = [1<<j for j in range(len(E)) if M>>j&1]
                        mask = next(p|q for p,q in product(bits,repeat=2)
                                    if all(N&(p|q)!=(p|q) for N in L if sgn*w[N]==opt))
                        L = [N for N in L if N&mask==mask]
                        probes += 1
                    best = min(sgn*w[N] for N in L)
                    assert all(X[N][t]==value for N in L if sgn*w[N]==best)
    return (1,1,int(tri>0),probes)


if __name__=='__main__':
    rng = Random(27)
    rows = []
    for n in (8,10,12):
        for _ in range(500):
            E = [e for e in combinations(range(n),2) if rng.random()<4/n]
            F = list(match(list(range(n)),E))
            if 2<=len(F)<=22:
                rows.append(check(E,F,rng.getrandbits(len(E))))
    print('families, multi-class, multi with rainbow triples, strict pin steps',
          tuple(map(sum,zip(*rows))))
    mixed = []
    for _ in range(80):
        E = [e for e in combinations(range(6),2) if rng.random()<.72]
        R = rng.getrandbits(len(E))
        R |= sum(1<<(len(E)+j) for j in range(0,10,2))
        E += [(i,i+1) for i in range(6,15)]+[(6,15)]
        F = list(match(list(range(16)),E))
        if F:
            mixed.append(check(E,F,R))
    print('mixed products',tuple(map(sum,zip(*mixed))))
    # K4 heights 0,1,2 plus a disjoint gain-5 cycle.
    E = list(combinations(range(4),2))+[(i,i+1) for i in range(4,13)]+[(4,13)]
    R = sum(1<<i for i in [1,2,3,6,8,10,12,14])
    example = check(E,list(match(list(range(14)),E)),R)
    assert example[1:3]==(1,1)
    print('two scales',example)

