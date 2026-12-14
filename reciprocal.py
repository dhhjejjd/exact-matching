"""Small exact checks of reciprocal trials and the sign obstruction."""
from collections import defaultdict
from itertools import combinations, permutations, product
from random import Random
from math import isqrt
from check import construct

rng = Random(812)


def matchings(vertices, edges):
    if not vertices:
        yield (), 1
        return
    i = vertices[0]
    for k,j in enumerate(vertices[1:]):
        if (i,j) in edges:
            for rest,sgn in matchings(vertices[1:k+1]+vertices[k+2:],edges):
                yield ((i,j),)+rest, sgn*(-1)**k*edges[i,j]


def nxt(n):
    n += 1
    while any(n%i == 0 for i in range(2,isqrt(n)+1)):
        n += 1
    return n


def trial(n, red, signs):
    groups = defaultdict(dict)
    for edges,sgn in matchings(tuple(range(n)),signs):
        groups[len(set(edges)&red)][frozenset(edges)] = sgn
    count = 0
    for family in groups.values():
        directions = set()
        for M,N in combinations(family,2):
            if family[M] == family[N]:
                continue
            # Check exposed two-vertex faces by enumerating recombinations.
            if any(H != M and H != N and H <= M|N for H in family):
                continue
            directions.add(tuple(sorted((tuple(sorted(M-N)),tuple(sorted(N-M))))))
        budget = sum(2*len(P)-4 for P,Q in directions)
        p = nxt(n+budget)
        labels = [[pow(a-i,-1,p) for i in range(n)] for a in range(n,p)]
        allowed = set(range(len(labels)))
        def cost(M,L):
            return sum(L[i]*L[j] for i,j in M)
        for P,Q in directions:
            bad = {a for a,L in enumerate(labels) if (cost(P,L)-cost(Q,L))%p == 0}
            assert len(bad) <= 2*len(P)-4
            allowed -= bad
        assert allowed
        for a in allowed:
            L = labels[a]
            best = min(cost(M,L) for M in family)
            assert len({family[M] for M in family if cost(M,L)==best}) == 1
        count += 1
    return count


def list_test():
    # Assign disjoint cycles to four unrelated row/column permutations.
    n = 2000
    cycles = []
    row_free, col_free = set(range(n)),set(range(n))
    for d in (1,2,1,2):
        edges,L = construct(d)
        def place(pool):
            labels = rng.sample(range(n),n)
            inv = {labels[i]:i for i in pool}
            a = next(a for a in range(n-L+1) if all(a+j in inv for j in range(L)))
            return labels,[inv[a+j] for j in range(L)]
        r,I = place(row_free)
        c,J = place(col_free)
        cycle = {(I[i],J[j]):v for (i,j),v in edges.items()}
        row_free.difference_update(i for i,j in cycle)
        col_free.difference_update(j for i,j in cycle)
        for a in range(d+2):
            for b in range(d+2-a):
                assert sum(v*r[i]**a*c[j]**b for (i,j),v in cycle.items()) == 0
        cycles.append(cycle)
    p = nxt(4*n)
    for a in range(2*n,p):
        if all(sum(v*pow(a-i,-1,p)*pow(a-n-j,-1,p)
                   for (i,j),v in z.items())%p for z in cycles):
            return
    raise AssertionError


def diamonds():
    # One diamond per edge. Compare actual lifted bipartite determinants.
    def parity(P):
        return (-1)**sum(i>j for i,j in combinations(P,2))
    for _ in range(8):
        signs = [[rng.choice([-1,1]) for j in range(21)] for i in range(21)]
        neg = set()
        for bits in product(range(2),repeat=9):
            family = {}
            for perm in permutations(range(3)):
                P = list(range(21))
                for i,j in enumerate(perm):
                    e = 3*i+j
                    h = 3+2*e+bits[e]
                    P[i],P[h] = h,j
                s = parity(P)
                for i,j in enumerate(P):
                    s *= signs[i][j]
                family[frozenset(enumerate(P))] = s
            assert len(set(family.values())) == 2
            for M,N in combinations(family,2):
                if family[M]!=family[N]:
                    neg.add(M^N)
        assert len(neg) >= 16


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    total = 0
    for n in (4,6,8):
        for _ in range(40):
            E = {e:rng.choice([-1,1]) for e in combinations(range(n),2)
                 if rng.random()<0.8}
            total += trial(n,{e for e in E if rng.randrange(2)},E)
    list_test()
    diamonds()
    print(total, "nonempty target families, list test and diamond tests passed")

