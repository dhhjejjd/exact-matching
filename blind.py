"""Hidden-class recombination for factor.md. Python 3.10+, beside faces.py.
Matchings are edge bitmasks. The input pool needs coordinate coverage only.
"""
from itertools import combinations
from random import Random
from faces import parts, match


class Reject(Exception):
    pass


def combine(E, R, A, pool, candidates):
    """Return raw red counts with witnesses, and the rejected masks."""
    E = tuple(E)
    def w(M):
        return (M&R).bit_count()
    def path(M,N):
        for p,q in parts(M,N,E):
            yield (q&R).bit_count()-(p&R).bit_count(),p|q
    def support(M):
        return {d for d,c in path(A,M) if d}
    def split(M,S):
        L = H = A
        for d,c in path(A,M):
            if d in S:
                L ^= c
            else:
                H ^= c
        return L,H
    def visit(P,history):
        active = set().union(*(support(M) for M in P))
        S = next((s for s in masks if active&s and active-s),None)
        if S is None:
            return {w(M):M for M in P}
        left,right = zip(*(split(M,S) for M in P))
        L = visit(set(left),history+[(S,True)])
        H = visit(set(right),history+[(S,False)])
        out = {}
        for x,M in L.items():
            for y,N in H.items():
                Z = M
                for d,c in path(M,N):
                    if d>0:
                        Z ^= c
                if w(Z)!=x+y-w(A):
                    raise Reject(S,'sum')
                U = support(Z)
                for T,inside in history:
                    if (U-T if inside else U&T):
                        raise Reject(T,'ancestor')
                out[w(Z)] = Z
        return out
    masks = list(dict.fromkeys(candidates))
    rejected = []
    while True:
        try:
            return visit(set(pool)|{A},[]),rejected
        except Reject as err:
            S,why = err.args
            masks.remove(S)
            rejected.append((S,why))


def trial(E,F,R,rng):
    """Oracle only for tests: hide classes, retain one witness per coordinate value."""
    E = tuple(E)
    w = {M:(M&R).bit_count() for M in F}
    A = min(F,key=w.get)
    r = len(E)//2+1
    colors = list(range(r+1))
    for M,N,P in combinations(F,3):
        a,b,c = sorted((w[M],w[N],w[P]))
        if a<b<c and all(len(parts(x,y,E))==1 for x,y in [(M,N),(N,P),(P,M)]):
            merge = {colors[b-a],colors[c-b],colors[c-a]}
            colors = [min(merge) if x in merge else x for x in colors]
    profiles = {M:[(q&R).bit_count()-(p&R).bit_count() for p,q in parts(A,M,E)]
                for M in F}
    active = set().union(*profiles.values())-{0}
    truth = {frozenset(d for d in active if colors[d]==i) for i in colors}-{frozenset()}
    pool = {A}
    for T in truth:
        lookup = {}
        rng.shuffle(F)
        for M in F:
            lookup[sum(d for d in profiles[M] if d in T)] = M
        pool.update(lookup.values())
    guesses = [frozenset(U) for k in range(1,len(active)+1)
               for U in combinations(sorted(active),k)]
    rng.shuffle(guesses)
    out,rejected = combine(E,R,A,pool,guesses)
    assert not any(T in truth for T,reason in rejected)
    assert set(out)==set(w.values()) and all(w[M]==k for k,M in out.items())
    return (1,len(truth)>1,len(set(w.values()))>len({w[M] for M in pool}),
            sum(reason=='sum' for T,reason in rejected),
            sum(reason=='ancestor' for T,reason in rejected))


if __name__=='__main__':
    rng = Random(741)
    rows = []
    for _ in range(500):
        E = [e for e in combinations(range(8),2) if rng.random()<.52]
        F = list(match(list(range(8)),E))
        if 2<=len(F)<=25:
            rows.append(trial(E,F,rng.getrandbits(len(E)),rng))
    print('graphs, multi, missing initially, sum rejects, ancestor rejects')
    print('general',tuple(map(sum,zip(*rows))))
    # Three paths of lengths 1,3,5 give heights 0,1,3.
    # Extra independent cycles give 0 or 4, 0 or 5 and 0 or 6.
    E = [(0,1),(0,2),(2,3),(1,3),(0,4),(4,5),(5,6),(6,7),(1,7)]
    R = sum(1<<i for i in (1,4,6,8))
    n = 8
    for g in (4,5,6):
        R |= sum(1<<(len(E)+2*i) for i in range(g))
        E += [(i,i+1) for i in range(n,n+2*g-1)]+[(n,n+2*g-1)]
        n += 2*g
    F = list(match(list(range(n)),E))
    rows = [trial(E,F,R,rng) for _ in range(120)]
    print('hidden products',tuple(map(sum,zip(*rows))))
    assert all(row[1] and row[2] for row in rows) and sum(row[3] for row in rows)>0

