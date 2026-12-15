"""Exact matching with marked edge lists near the deficiency bound.
Python 3.10+, NetworkX. Undirected edges are sorted pairs of integers.
Slots can overlap. The algorithm assumes the cycle bound in repairpairs.md.
"""
from functools import lru_cache
from itertools import combinations, product
from random import Random

import networkx as nx


def match(G):
    return frozenset(tuple(sorted(e)) for e in nx.max_weight_matching(G,maxcardinality=True))


class Exposure:
    """Maximum matching exposure matroid, with loops retained."""
    def __init__(self, H):
        self.H = H
        self.nu = len(match(H))
        self.r = len(H)-2*self.nu

    def independent(self, X):
        return len(X) <= self.r and len(match(self.H.subgraph(self.H.nodes-X))) == self.nu


def retain(mat, edges, t):
    """Hitting all products of flat complements, sparse graph input."""
    if t < 1:
        raise ValueError('use t >= 1')
    if mat.r < 2:
        return ()
    @lru_cache(None)
    def inside(I, x):
        return x in I or not mat.independent(I | {x})

    if t == 1:
        # L subset P. Keep x,y independent modulo L, and at least one
        # outside P. Each positive separation increases exterior-square rank.
        chosen = []
        for x,y in sorted(set(edges)):
            @lru_cache(None)
            def test(I,J):
                if x in I or y in I or not mat.independent(I | {x,y}):
                    return False
                if inside(J,x) and inside(J,y):
                    return False
                for u,v in chosen:
                    if inside(I,u) or inside(I,v) or (inside(J,u) and inside(J,v)):
                        continue
                    def extend(K,z):
                        return K if inside(K,z) else K | {z}
                    return (test(extend(I,u),extend(J,u)) or
                            test(extend(I,v),extend(J,v)) or
                            test(I,extend(extend(J,u),v)))
                return True
            if test(frozenset(),frozenset()):
                chosen.append((x,y))
        assert len(chosen) <= mat.r*(mat.r-1)//2
        return tuple(chosen)

    # Test a flat exclusions on the first endpoint and b on the second.
    # Reversing pairs makes a<=b sufficient.
    def separate(pair, kept, a, b):
        @lru_cache(None)
        def dfs(state):
            if any(inside(I,pair[int(i>=a)]) for i,I in enumerate(state)):
                return False
            for u,v in kept:
                if not any(inside(I, v if i>=a else u) for i,I in enumerate(state)):
                    for i,I in enumerate(state):
                        z = v if i>=a else u
                        if dfs(state[:i]+(I | {z},)+state[i+1:]):
                            return True
                    return False
            return True
        return dfs((frozenset(),)*(a+b))

    result = set()
    for a in range(1,(t+1)//2+1):
        b = t+1-a
        kept = []
        for u,v in sorted(set(edges)):
            for pair in [(u,v),(v,u)]:
                if separate(pair, kept, a, b):
                    kept.append(pair)
                    result.add((u,v))
        assert len(kept) <= mat.r**(a+b)
    return tuple(sorted(result))


def exact_layer(H, lists, t):
    """Solve at equality. Output is a pair (ordered marked edges, base edges)."""
    mat = Exposure(H)
    if mat.r != 2*len(lists):
        return None
    reduced = [retain(mat,L,t) for L in lists]
    for chosen in product(*reduced):
        X = {v for e in chosen for v in e}
        if len(X) == mat.r:
            B = match(H.subgraph(H.nodes-X))
            if len(B) == mat.nu:
                return chosen,B
    return None


def solve(H, lists, t=1):
    """For larger targets guess only exceptional edges, then reduce to equality."""
    lists = [tuple(sorted(set(L))) for L in lists]
    nu = len(match(H))
    d2 = len(H)-2*nu
    if d2%2 or 2*len(lists) < d2 or 2*len(lists) > len(H):
        return None
    excess = len(lists)-d2//2
    if not excess:
        return exact_layer(H, lists, t)
    D = {v for v in H if len(match(H.subgraph(H.nodes-{v}))) == nu}
    A = {u for v in D for u in H[v]}-D
    C = set(H)-A-D
    components = list(nx.connected_components(H.subgraph(D)))
    pool = [(i,e) for i,L in enumerate(lists) for e in L]
    pool += [(-1,tuple(sorted(e))) for e in H.edges if A.intersection(e)]
    for size in range(min(len(H)//2,3*excess)+1):
        for pinned in combinations(pool,size):
            used = {v for _,e in pinned for v in e}
            if len(used) != 2*size:
                continue
            fixed = {i:e for i,e in pinned if i >= 0}
            if len(fixed) != sum(i>=0 for i,e in pinned):
                continue
            close = C.union(*(S for S in components if used & S))-used
            B = match(H.subgraph(close))
            if 2*len(B) != len(close):
                continue
            live = set(H)-used-close
            rest = [[e for e in L if set(e)<=live] for i,L in enumerate(lists) if i not in fixed]
            ans = exact_layer(H.subgraph(live).copy(), rest, t)
            if ans is not None:
                it = iter(ans[0])
                all_slots = tuple(fixed[i] if i in fixed else next(it) for i in range(len(lists)))
                return all_slots, B | ans[1] | {e for i,e in pinned if i < 0}
    return None


def brute(H, lists):
    """Branch on an uncovered vertex, without matching or matroid oracles."""
    @lru_cache(None)
    def rec(V, I):
        if not V:
            return not I
        u = min(V)
        if any(rec(V-{u,v},I) for v in H[u] if v in V):
            return True
        return any(rec(V-set(e),I-{i}) for i in I for e in lists[i] if u in e and set(e)<=V)
    return rec(frozenset(H),frozenset(range(len(lists))))


def test():
    rng = Random(214513)
    cases = [0,0,0]
    def check(H,L,t):
        ans = solve(H,L,t)
        assert (ans is not None) == brute(H,L)
        gap = len(L) - (len(H)//2-len(match(H)))
        cases[0 if gap<0 else 1 if gap==0 else 2] += 1
        if ans is None:
            return
        P,B = ans
        assert len(P)==len(L) and all(e in S for e,S in zip(P,L))
        assert all(H.has_edge(*e) for e in B)
        assert sorted(v for e in (*P,*B) for v in e) == sorted(H)

    # Every pair on four vertices can be absent, plain, or marked.
    edges = list(combinations(range(4),2))
    for signs in product(range(3),repeat=6):
        H = nx.empty_graph(4)
        H.add_edges_from(e for e,z in zip(edges,signs) if z==1)
        R = [e for e,z in zip(edges,signs) if z==2]
        for p in range(3):
            check(H,[R]*p,1)

    # Up to eight vertices: at most two disjoint odd cycles in a simple graph.
    for i in range(130):
        n = rng.choice([6,8])
        edges = list(combinations(range(n),2))
        if i%2 == 0:
            edges = [(u,v) for u,v in edges if u < n//2 <= v]
        H = nx.empty_graph(n)
        H.add_edges_from(e for e in edges if rng.random()<0.27)
        R = [e for e in edges if not H.has_edge(*e)]
        L = [[e for e in R if rng.random()<0.38] for _ in range(rng.randrange(1,4))]
        check(H,L,1+i%2)

    # The two triangles are individually bad and jointly obstruct t=1.
    H = nx.empty_graph(6)
    H.add_edges_from([(0,1),(1,2),(3,4),(4,5)])
    R = [(0,2),(3,5),(0,3)]
    check(H,[R],2)
    assert retain(Exposure(H),R,2) and not brute(H,[R[:2]])
    # Two parallel classes after prescribing (0,1). Deliberately applying
    # the one-class rule outside its promise loses the unique repair.
    H = nx.empty_graph(8)
    H.add_edges_from([(6,i) for i in (0,2,4)]+[(7,i) for i in (1,3,5)])
    F = [(0,1),(0,5),(1,4),(2,4),(3,5),(4,5)]
    assert retain(Exposure(H),F,1) == tuple(F[:-1])
    assert solve(H,[F,[(0,1)]],1) is None
    check(H,[F,[(0,1)]],2)
    assert solve(H,[F,[(0,1)]],2)[0] == ((4,5),(0,1))

    # Every cross pair of the 2p singleton groups is indispensable.
    for p in (1,2,3,4):
        H = nx.empty_graph(2*p)
        R = list(product(range(p),range(p,2*p)))
        assert set(retain(Exposure(H),R,1)) == set(R)
        R = list(combinations(range(2*p),2))
        assert set(retain(Exposure(H),R,1)) == set(R)
    # Repeated endpoint options are genuinely compressed.
    H = nx.empty_graph(20)
    for i in range(4):
        H.add_edges_from((5*i+j,5*i+k) for j in range(3) for k in (3,4))
    R = [(5*i+x,5*j+y) for i in (0,1) for j in (2,3) for x in range(3) for y in range(3)]
    kept = retain(Exposure(H),R,1)
    assert len(kept)==4 and solve(H,[R,R],1)
    # Check every completable outside matching of one further marked edge.
    covered = 0
    for i in range(40):
        H = nx.empty_graph(8)
        for center,start in [(6,0),(7,3)]:
            H.add_edges_from((center,v) for v in range(start,start+3))
        t = 1+i%2
        # For t=1 both the list and the outside edge respect the bipartition.
        options = list(product(range(3),range(3,6))) if t==1 else list(combinations(range(6),2))
        L = [e for e in options if rng.randrange(4)]
        small = retain(Exposure(H),L,t)
        for e in options:
            assert brute(H,[L,[e]]) == brute(H,[small,[e]])
            covered += 1
    print('below/equal/above',cases,'compression',len(R),'to',len(kept),'contexts',covered)


if __name__ == '__main__':
    test()
