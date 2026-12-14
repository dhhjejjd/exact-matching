"""Independent bitmask checks of the conditional mod-three pin lemma."""
from functools import lru_cache
from itertools import combinations, product
from random import Random


def tables(n,edges):
    adj = [[] for _ in range(n)]
    for a,b,w in edges:
        adj[a].append((b,w))
        adj[b].append((a,w))

    @lru_cache(None)
    def residues(mask):
        if not mask:
            return frozenset([0])
        i = (mask & -mask).bit_length()-1
        rest = mask ^ (1<<i)
        return frozenset((s+w)%3 for j,w in adj[i] if rest>>j & 1
                         for s in residues(rest ^ (1<<j)))
    return residues


def bits(V):
    return sum(1<<i for i in V)


def check(h,t,H,extra):
    # First outside pair is h,h+1 and its replacement uses ports 0,1.
    N = h+2*t
    P = [(i,i+1,0) for i in range(h,N,2)]
    E = [(a,b,0) for a,b in H]+P+[(h,0,1),(h+1,1,0)]+extra
    R = tables(N,E)
    full,core = (1<<N)-1,(1<<h)-1
    A = 3
    ports = {v for u,v,w in extra if u>=h+2 and 2<=v<h}
    pairs = [bits(X) for X in combinations(ports,2)]
    if not R(core) or not R(core^A) or any(not R(core^X) for X in pairs):
        return None
    bad = [X for X in pairs if not R(core^A^X)]
    triangle = any(not X&Y and not R(core^X^Y) for X,Y in combinations(bad,2))
    all_values = R(full)
    pinned = {(1+x)%3 for x in R(full^A^(3<<h))}
    assert {0,1} <= all_values and 1 in pinned
    if len(all_values)==2 and len(pinned)>1:
        assert triangle
    return len(all_values),len(pinned),triangle


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    K = list(combinations(range(6),2))
    missing = [(0,1),(2,3),(4,5)]
    H = [e for e in K if e not in missing]
    X = [(8,2,1),(9,3,0),(10,4,1),(11,5,0)]
    assert check(6,3,H,X)==(2,2,True)
    # A single conflict with A is allowed.
    assert check(6,2,H,X[:2])==(2,1,False)
    # Exhaust the core graph and both of the remaining switch gains.
    valid = failures = 0
    for mask in range(1<<len(K)):
        H = [edge for i,edge in enumerate(K) if mask>>i & 1]
        for c,d in product(range(3),repeat=2):
            ans = check(6,3,H,[(8,2,c),(9,3,0),(10,4,d),(11,5,0)])
            if ans:
                valid += 1
                failures += ans[:2]==(2,2)
    print("three switches:",valid,"admissible,",failures,"nonforcing with two residues")
    rng = Random(349)
    tested = 0
    for _ in range(1000):
        H = [e for e in combinations(range(8),2) if rng.random()<0.68]
        extra = [(i,j,rng.randrange(3)) for i in range(8,16) for j in range(i)
                 if (j,i) not in [(8,9),(10,11),(12,13),(14,15)]
                 and (i,j) not in [(8,0),(9,1)] and rng.random()<0.19]
        if check(8,4,H,extra):
            tested += 1
    print("random instances passing hypotheses:",tested)

