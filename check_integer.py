"""Independent enumeration and stress tests for integer.py."""
from random import Random
from itertools import combinations
from integer import solve, prune, cycles, nodes, val

rng = Random(1209)


def brute(V,w):
    if not V:
        yield frozenset()
        return
    i = min(V)
    for j in sorted(V-{i}):
        if (i,j) in w:
            for F in brute(V-{i,j},w):
                yield F|{(i,j)}


def verify(V,w,M,k):
    assert M<=w.keys() and len(M)*2==len(V) and nodes(M)==set(V)
    assert val(M,w)==k


def small():
    queries = cubes = 0
    for n in (4,6,8):
        V = set(range(n))
        for _ in range(18):
            w = {e:rng.randrange(-1,3) for e in combinations(range(n),2)
                 if rng.random()<0.64}
            family = list(brute(V,w))
            costs = {M:val(M,w) for M in family}
            D = max([1]+[abs(costs[M]-costs[N]) for M,N in combinations(family,2)
                        if len(list(cycles(M,N)))==1])
            for k in range(min(costs.values(),default=0)-1,max(costs.values(),default=0)+2):
                M = solve(V,w,k,D)
                assert (M is not None)==(k in costs.values())
                if M is not None:
                    verify(V,w,M,k)
                queries += 1
            if not family:
                continue
            A = min(family,key=costs.get)
            B = max(family,key=costs.get)
            C = list(cycles(A,B))
            # Test every modulus, including ones the pruning rule would skip.
            for d in range(1,D+1):
                active = [c for c in C if (val(B&c,w)-val(A&c,w))%d==0]
                union = A.union(*active)
                for r in {x%d for x in costs.values()}:
                    Y = min((M for M in family if costs[M]%d==r),key=lambda M:len(M-union))
                    broken = [c for c in active if not (A&c<=Y or B&c<=Y)]
                    assert sum(val(B&c,w)-val(A&c,w) for c in broken)<=2*(d-1)*D
                    cubes += 1
    print("small queries and residue representatives",queries,cubes)


def large():
    w = {}
    for i in range(0,8000,4):
        w[i,i+1] = w[i+2,i+3] = 0
        w[i,i+2] = w[i+1,i+3] = 1
    # One exceptional component also admits gain 1, breaking its gain-2 cycle.
    w[0,3],w[1,2] = 1,0
    d,ids = prune([2]*2000,2)
    assert d==2 and len(ids)==2000
    for k in (2000,2001):
        M = solve(range(8000),w,k,2)
        verify(range(8000),w,M,k)
        assert ((0,3) in M)==(k%2==1)
    print("8000 vertices, both interior targets recovered")


def dense():
    for D in range(1,19):
        for _ in range(8):
            g = rng.randint(1,D)
            W = [g*rng.randint(1,D//g) for _ in range(1500*D)]
            W += [rng.randint(1,D) for _ in range(D)]
            d,ids = prune(W,D)
            assert sum(W)-sum(W[i] for i in ids)<=206*D*D
            rng.shuffle(ids)
            loss = 0
            while ids and loss+W[ids[-1]]<=2*(d-1)*D:
                loss += W[ids.pop()]
            reachable = 1
            for i in ids:
                reachable |= reachable << (W[i]//d)
            m = 101*(D//d)**2
            width = reachable.bit_length()-2*m
            if width>0:
                mask = (1<<width)-1
                assert (reachable>>m)&mask==mask
    print("144 pruned and damaged multisets passed")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    small()
    large()
    dense()

