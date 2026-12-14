"""Independent checks for anchors.py."""
from random import Random
from itertools import combinations
from anchors import colorful, shortcut, pack, solve, restore, val, nodes, period
from check_integer import brute, verify

rng = Random(74)


def small():
    tests = 0
    for n in (4,6,8,10):
        V = set(range(n))
        for _ in range(14):
            w = {e:rng.randrange(2) for e in combinations(V,2) if rng.random()<0.7}
            all_pm = list(brute(V,w))
            if not all_pm:
                continue
            A = min(all_pm,key=lambda M:val(M,w))
            B = max(all_pm,key=lambda M:val(M,w))
            for radius in range(2,min(5,n//2)+1):
                for mod in (2,3,5):
                    residues = {val(M,w)%mod for M in all_pm if len(A-M)<=radius}
                    for r in range(mod):
                        rep = colorful(A,w,radius,mod,r)
                        assert (rep is not None)==(r in residues)
                        if rep is not None:
                            assert rep in all_pm and len(A-rep)<=radius and val(rep,w)%mod==r
            sums = {val(M,w) for M in all_pm}
            L = next(l for l in range(2,n//2+2) if all(shortcut(M,w,l) for M in [A,B]))
            for k in range(min(sums),max(sums)+1):
                result = solve(V,w,k,L,(A,B))
                assert (result is not None)==(k in sums)
                if result is not None:
                    verify(V,w,result,k)
                tests += 1
    print("brute force comparisons",tests)


def blocks(r):
    # Two complete diagonal bipartite blocks plus two sparse cross matchings.
    w = {(i,j+2*r):int(i!=j) for i in range(2*r) for j in range(2*r)
         if i//r==j//r or i%r==j%r}
    A = frozenset((i,i+2*r) for i in range(2*r))
    B = frozenset((i,2*r+r*(i//r)+(i+1)%r) for i in range(2*r))
    return A,B,w


def long():
    L = 5
    A,B,w = blocks(631)
    # All oriented anchor edges fall in four classes, each fully joined.
    for F in A,B:
        for j in range(2):
            part = [(a,b) for a,b in F if a//631==j]
            assert len(part)==631 and all((a,v) in w for a,b in part for u,v in part)
    for F,G,cost in [(A,B,w),(B,A,{e:1-x for e,x in w.items()})]:
        packed = pack(F,G,cost,L)
        used = set()
        for Z,g in packed:
            assert not used & nodes(Z)
            used |= nodes(Z)
            verify(range(2524),cost,F^Z,g)
        print("long cycle packing",len(packed),sum(g for Z,g in packed),"of",len(F))
    # On a smaller graph verify the negative shortcut test on a third matching.
    F,G,cost = blocks(6)
    X = frozenset((i,12+(i+6)%12) for i in range(12))
    assert shortcut(F,cost,L) and shortcut(G,cost,L) and not shortcut(X,cost,L)


def correction():
    # Complete bipartite graph: both endpoint matchings satisfy L=3.
    # The 24 gain-two switches alone cannot realize 23. A three-cycle can.
    n = 48
    A = frozenset((i,n+i) for i in range(n))
    B = frozenset((i,n+(i^1)) for i in range(n))
    w = {(i,n+j):int(i!=j) for i in range(n) for j in range(n)}
    V = set(range(2*n))
    # k=23 is inside the optional local test (12 <= 23 <= 24).
    assert restore(A,pack(A,B,w,3),w,23) is None
    M = solve(V,w,23,3,(A,B))
    verify(V,w,M,23)
    assert period([2]*2000+[1],3)==2
    verify(V,w,solve(V,w,23,3,(A,B),use_colors=False),23)
    print("odd correction recovered",val(M,w))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    small()
    long()
    correction()

