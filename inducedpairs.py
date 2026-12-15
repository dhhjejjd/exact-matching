"""Rank-oracle pair representatives. Python 3.10+, NetworkX and repairpairs.py.
Edges are unordered pairs of distinct integer labels. No parameter is needed.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb
from random import Random

import networkx as nx
import repairpairs as rp


def outside(M, I, x):
    return x not in I and M.independent(I | {x})


def rectangle(M, pairs, base):
    """The second flat must contain base. First coordinates are spanned by it."""
    keep = []
    for x, y in pairs:
        @lru_cache(None)
        def search(I, J):
            if not outside(M, I, x) or not outside(M, J, y):
                return False
            for u, v in keep:
                if outside(M, I, u) and outside(M, J, v):
                    return search(I | {u}, J) or search(I, J | {v})
            return True
        if search(frozenset(), base):
            keep.append((x, y))
    return keep


def representatives(M, edges, stats=None):
    edges = sorted({tuple(sorted(e)) for e in edges})
    adj = {}
    for x, y in edges:
        assert x != y
        adj.setdefault(x, {x}).add(y)
        adj.setdefault(y, {y}).add(x)
    centers = set()
    pivots = []
    for x, y in edges:
        B = frozenset()
        for z in sorted(centers & (adj[x] | adj[y])):
            if outside(M, B, z):
                B = B | {z}
        if not B.intersection((x, y)) and M.independent(B | {x, y}):
            centers.update((x, y))
            pivots.append((x, y))
    result = set()
    sizes = []
    for c in sorted(centers):
        base = frozenset({c})
        for a in sorted(adj[c]-{c}):
            if outside(M, base, a):
                result.add(tuple(sorted((c, a))))
                base = base | {a}
        pairs = [(a, b) for a in sorted(adj[c]-{c}) for b in sorted(adj[a]-adj[c])]
        rect = rectangle(M, pairs, base)
        sizes.append((len(rect), len(base)))
        for a, b in rect:
            result.add(tuple(sorted((a, b))))
    if stats is not None:
        stats.update(pivots=pivots, sizes=sizes)
    return tuple(sorted(result))


def rainbow(M, lists):
    """Choose one edge per list with distinct, jointly independent endpoints."""
    if 2*len(lists) > M.r:
        return None

    class Truncated:
        r = 2*len(lists)

        @staticmethod
        def independent(X):
            return len(X) <= Truncated.r and M.independent(X)

    for edges in product(*(representatives(Truncated, L) for L in lists)):
        X = frozenset(v for e in edges for v in e)
        if len(X) == Truncated.r and M.independent(X):
            return edges
    return None


def equality(H, lists):
    M = rp.Exposure(H)
    if M.r != 2*len(lists):
        return None
    chosen = rainbow(M, lists)
    if chosen is not None:
        X = {v for e in chosen for v in e}
        return chosen, rp.match(H.subgraph(H.nodes-X))
    return None


def free_tail(H, restricted, extra, q):
    """Equality case with q copies of one unrestricted list at the end."""
    M = rp.Exposure(H)
    if M.r != 2*(len(restricted)+q):
        return None
    for chosen in product(*(representatives(M, L) for L in restricted)):
        X = {v for e in chosen for v in e}
        if len(X) != 2*len(chosen) or not M.independent(X):
            continue
        G = nx.Graph()
        G.add_nodes_from(H.nodes-X)
        G.add_edges_from((x,y) for x,y in extra if x in G and y in G)
        G.add_edges_from(H.subgraph(G.nodes).edges, weight=2)
        B, tail = set(), []
        for x,y in nx.max_weight_matching(G, maxcardinality=True):
            e = tuple(sorted((x,y)))
            if H.has_edge(x,y):
                B.add(e)
            else:
                tail.append(e)
        if len(B) == M.nu and len(tail) == q:
            return chosen + tuple(tail), B
    return None


def solve(H, lists):
    """Exceptional-edge enumeration following repairpairs.py."""
    n = len(H)
    nu = len(rp.match(H))
    b = len(lists) - (n//2 - nu)
    if n % 2 or b < 0 or 2*len(lists) > n:
        return None
    if b == 0:
        return equality(H, lists)
    D = {v for v in H if len(rp.match(H.subgraph(H.nodes-{v}))) == nu}
    A = {u for v in D for u in H[v]} - D
    C = set(H)-A-D
    parts = list(nx.connected_components(H.subgraph(D)))
    pool = [(i, e) for i, L in enumerate(lists) for e in L]
    pool += [(-1, e) for e in H.edges if A.intersection(e)]
    for size in range(min(n//2, 3*b)+1):
        for pins in combinations(pool, size):
            used = {v for _, e in pins for v in e}
            fixed = {i:e for i, e in pins if i >= 0}
            if len(used) != 2*size or len(fixed) != sum(i >= 0 for i, e in pins):
                continue
            close = C.union(*(P for P in parts if used & P))-used
            B = rp.match(H.subgraph(close))
            if 2*len(B) != len(close):
                continue
            live = set(H)-used-close
            rest = [[e for e in L if set(e) <= live]
                    for i, L in enumerate(lists) if i not in fixed]
            ans = equality(H.subgraph(live).copy(), rest)
            if ans is not None:
                it = iter(ans[0])
                marked = tuple(fixed[i] if i in fixed else next(it) for i in range(len(lists)))
                return marked, B | ans[1] | {tuple(sorted(e)) for i,e in pins if i < 0}
    return None


class Binary:
    def __init__(self, r, cols):
        self.r = r
        self.cols = cols

    def independent(self, X):
        span = {0}
        for x in X:
            a = self.cols[x]
            if a in span:
                return False
            span |= {a ^ z for z in span}
        return True


class Paving:
    r = 4

    def __init__(self, s):
        self.forbidden = {frozenset((2*i, 2*i+1, 2*s+2*j, 2*s+2*j+1))
                          for i in range(s) for j in range(s) if i != j}

    def independent(self, X):
        return len(X) <= 4 and frozenset(X) not in self.forbidden


def test():
    rng = Random(67181)
    counts = [0, 0, 0]

    def check(M, n, F, linear=True):
        stats = {}
        kept = representatives(M, F, stats)
        assert set(kept) <= set(F)
        if linear:
            assert all(k <= d*(M.r-d) for k,d in stats['sizes'])
        def works(W, edges):
            return any(W.isdisjoint(e) and M.independent(W.union(e)) for e in edges)
        for k in range(M.r-1):
            for W in map(frozenset, combinations(range(n), k)):
                if M.independent(W):
                    assert works(W, F) == works(W, kept)
                    counts[0] += 1
        return kept, stats

    for i in range(110):
        r = rng.randint(2, 6)
        n = rng.randint(r+2, 12)
        cols = [1 << j for j in range(r)] + [rng.randrange(1 << r) for _ in range(n-r)]
        rng.shuffle(cols)
        M = Binary(r, cols)
        F = [e for e in combinations(range(n), 2) if rng.random() < 0.46]
        check(M, n, F)
    s = 8
    F = [(2*i, 2*i+1) for i in range(s)]
    assert check(Paving(s), 4*s, F, False)[0] == tuple(F)
    # Vamós: four disjoint pairs, all but one pair of pairs forbidden.
    V = Paving(2)
    V.forbidden = {frozenset((2*i, 2*i+1, 2*j, 2*j+1))
                   for i,j in combinations(range(4), 2) if (i,j) != (2,3)}
    for _ in range(80):
        check(V, 8, [e for e in combinations(range(8), 2) if rng.random() < 0.32], False)
    # No pivot star works. Only the second hop can supply the missing pair.
    kept, stats = check(Binary(3, [4,5,4,2,1]), 5, [(0,1), (0,2), (2,3)])
    assert stats['pivots'] == [(0,1)] and kept == ((0,1), (2,3))

    # Half-graph on a rank-four exposure instance with m different bad classes.
    m = 10
    H = nx.empty_graph(4*m)
    w, z = 4*m-2, 4*m-1
    for i in range(m):
        H.add_edges_from((2*m+i, v) for v in (2*i, 2*i+1, w))
    H.add_edges_from(product(range(3*m, w), range(0, 2*m, 2)))
    F = [(2*i, 2*j+1) for i in range(m) for j in range(i, m)]
    W = frozenset((w,z))
    M = rp.Exposure(H)
    assert M.r == 4
    stats = {}
    kept = representatives(M, F, stats)
    assert len(stats['pivots']) <= comb(M.r, 2)
    assert len(kept) < len(F)
    for e in F:
        i, j = e[0]//2, e[1]//2
        assert M.independent(W.union(e)) == (i != j)
        if i == j:
            assert M.independent(frozenset((*e, z, 2*((i+1)%m))))
    assert any(M.independent(W.union(e)) for e in kept)
    assert solve(H, [F, [(w,z)] + [(2*i,z) for i in range(m)]])
    print('half-graph', len(F), 'to', len(kept), 'pivots', len(stats['pivots']))

    def compare(H, L):
        ans = solve(H, L)
        expected = rp.brute(H, L)
        gap = 2*len(L) - len(H) + 2*len(rp.match(H))
        counts[1 + int(gap > 0)] += 1
        results = [ans]
        if L and gap == 0:
            q = 1
            while q < len(L) and L[-q-1] == L[-1]:
                q += 1
            results.append(free_tail(H, L[:-q], L[-1], q))
        for answer in results:
            assert (answer is not None) == expected
            if answer is None:
                continue
            P, B = answer
            assert len(P) == len(L) and all(e in A for e, A in zip(P, L))
            assert all(H.has_edge(*e) for e in B)
            assert sorted(v for e in (*P, *B) for v in e) == sorted(H)

    E = list(combinations(range(4), 2))
    for assignment in product(range(3), repeat=len(E)):
        H = nx.empty_graph(4)
        H.add_edges_from(e for e, z in zip(E, assignment) if z == 1)
        F = [e for e, z in zip(E, assignment) if z == 2]
        for p in range(3):
            compare(H, [F]*p)
    for _ in range(120):
        n = rng.choice([6, 8])
        H = nx.empty_graph(n)
        E = list(combinations(range(n), 2))
        H.add_edges_from(e for e in E if rng.random() < 0.24)
        L = [[e for e in E if rng.random() < 0.28] for _ in range(rng.randint(1, 3))]
        compare(H, L)

    # At excess one every edge of the first star can be forced.
    H = nx.empty_graph(2*m+2)
    H.add_edges_from((2*i, 2*i+1) for i in range(m))
    for i, j in product(range(m), repeat=2):
        assert rp.brute(H, [[(2*i, 2*m)], [(2*j+1, 2*m+1)]]) == (i == j)
    print('contexts, at/below bound, above bound', counts)


if __name__ == '__main__':
    test()
