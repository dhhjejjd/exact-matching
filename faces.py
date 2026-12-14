"""Exact finite checks for faces.md. Standard library, Python 3."""
from itertools import combinations, permutations
from random import Random


def match(U, E):
    if not U:
        yield 0
        return
    for j in range(1,len(U)):
        e = (U[0], U[j])
        if e in E:
            for rest in match(U[1:j]+U[j+1:], E):
                yield rest | (1<<E.index(e))


from functools import lru_cache

@lru_cache(maxsize=4096)
def parts(A,B,E):
    D = A ^ B
    ans = []
    while D:
        C = D & -D
        V = set(E[C.bit_length()-1])
        while True:
            old = C
            for j,pair in enumerate(E):
                if D>>j&1 and not V.isdisjoint(pair):
                    C |= 1<<j
                    V.update(pair)
            if C==old:
                break
        D ^= C
        ans.append((A&C,B&C))
    return ans


def gains(A,B,R,E):
    return sorted(d for a,b in parts(A,B,E) if (d:=(b&R).bit_count()-(a&R).bit_count()))


def check(E, F, colors):
    # Three matchings alone on their union expose a triangular face.
    # For bipartite graphs these are all the triangles.
    E = tuple(E)
    triples = []
    for a,b,c in combinations(F,3):
        U = a|b|c
        if sum(not (x & ~U) for x in F)==3:
            triples.append((a,b,c))
    total = good = pairs = missed = 0
    for R in colors:
        total += 1
        w = {x:(x&R).bit_count() for x in F}
        ok = all(len({w[a],w[b],w[c]})<3 for a,b,c in triples)
        good += ok
        lo,hi = min(w.values()),max(w.values())
        S = set(w.values())
        for A in F:
            if w[A]!=lo:
                continue
            for B in F:
                if w[B]!=hi:
                    continue
                H = gains(A,B,R,E)
                sums = {lo}
                for d in H:
                    sums |= {x+d for x in sums}
                assert sums<=S
                if not ok:
                    missed += sums!=S
                    continue
                pairs += 1
                assert sums==S
                for M in F:
                    assert sorted(gains(A,M,R,E)+gains(M,B,R,E))==H
    return total,good,pairs,missed


def bip():
    E = [(i,j+4) for i in range(4) for j in range(4)]
    allpm = list(match(list(range(8)),E))
    unions = {0}
    for M in allpm:
        unions |= {x|M for x in unions}
    unions.remove(0)
    P = list(permutations(range(4)))
    stats = []
    while unions:
        G = min(unions)
        edges = [(i,j-4) for t,(i,j) in enumerate(E) if G>>t&1]
        for p in P:
            for q in P:
                unions.discard(sum(1<<(4*p[i]+q[j]) for i,j in edges))
        colors = [0]
        for i,j in edges:
            colors += [x|(1<<(4*i+j)) for x in colors]
        stats.append(check(E,[x for x in allpm if not x&~G],colors))
    print('4 by 4 representatives',len(stats),tuple(map(sum,zip(*stats))))


if __name__=='__main__':
    bip()
    E = [(0,1),(0,2),(2,3),(1,3),(0,4)]+[(i,i+1) for i in range(4,11)]+[(1,11)]
    F = list(match(list(range(12)),E))
    R = sum(1<<i for i in [1,3,4,6,8,10,12])
    assert sorted((m&R).bit_count() for m in F)==[0,2,5]
    assert check(E,F,[R])==(1,0,0,1)
    E = list(combinations(range(4),2))
    F = list(match(list(range(4)),E))
    # Matching sides 01+23, 02+13, 03+12 have counts 0,1,2.
    assert check(E,F,[sum(1<<i for i in [1,2,3])])==(1,0,0,1)
    E = list(combinations(range(6),2))
    F = list(match(list(range(6)),E))
    print('K6',check(E,F,range(1<<15)))
    rng = Random(17)
    stats = []
    for _ in range(150):
        E = [e for e in combinations(range(8),2) if rng.random()<.48]
        F = list(match(list(range(8)),E))
        if F:
            stats.append(check(E,F,[rng.randrange(1<<len(E)) for _ in range(30)]))
    print('general samples',tuple(map(sum,zip(*stats))))

