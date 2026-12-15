"""Crossing lists with one tight side, on BvN graphs (upperlinks.md).
Requires NetworkX and slotpivot.py, also repairpairs.py for totals.
Sides use disjoint integer names.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from random import Random

import networkx as nx
from slotpivot import oracle, pm


def matching(G):
    return tuple(sorted(tuple(sorted(e)) for e in
                        nx.max_weight_matching(G,maxcardinality=True)))


def without(G,S):
    return G.subgraph(set(G)-set(S)).copy()


def solve(U,H,lists,stats=None):
    """Return (cross edges in slot order, upper completion, lower completion).
    None certifies absence under the BvN promise and tight-side assumption.
    """
    lists = tuple(tuple(sorted(set(L))) for L in lists)
    stats = Counter() if stats is None else stats
    t = len(lists)
    nu = len(matching(U))
    if len(U)-2*nu != t:
        raise ValueError('upper deficiency must equal the slot count')
    if t == 0:
        return ((),matching(U),matching(H)) if pm(H) else None
    d = len(H)-2*len(matching(H))
    if d > t or t > len(H) or (len(H)-t)%2:
        return None
    if any(not L for L in lists):
        return None

    @lru_cache(None)
    def independent(X):
        return len(X) <= t and len(matching(without(U,X))) == nu

    @lru_cache(None)
    def outside(I,u):
        return u not in I and independent(I | {u})

    lists = tuple(tuple(e for e in L if outside(frozenset(),e[0])) for L in lists)
    if any(not L for L in lists):
        return None
    J = H.copy()
    start = min(H)-d
    dummy = frozenset(range(start,start+d))
    J.add_edges_from(product(dummy,H))
    assert pm(J)
    basis = oracle(J)
    m = d+t-1

    def fix(D,S):
        X = frozenset(e[0] for e in S.values())
        Y = frozenset(e[1] for e in S.values())
        if min(len(X),len(Y)) != len(S) or not independent(X):
            return None
        rest = [tuple((x,y) for x,y in L if x not in X and y not in Y)
                for i,L in enumerate(D) if i not in S]
        ans = solve(without(U,X),without(H,Y),rest,stats)
        if ans is not None:
            it = iter(ans[0])
            return tuple(S[i] if i in S else next(it) for i in range(t)),ans[1],ans[2]
        return None

    def classify(A,B,D,j):
        # Result: low block, high record pools, or a domain split.
        pool = [set(),set()]
        tested = set()
        @lru_cache(None)
        def visit(F):
            live = []
            for h,L in enumerate((A,B)):
                live.append([e for e in L if outside(F[2*h],e[0])
                             and outside(F[2*h+1],e[0])])
            if not all(live):
                return None
            index = [{v:(u,v) for u,v in L} for L in live]
            I,K = basis(index[0],index[1],m)
            if len(I) < m:
                if all(not T for T in F):
                    return 'low',K
                return 'split',(F,live)
            for h,Z in enumerate((I,K)):
                pool[h].update(index[h][v] for v in Z)
            for a,b in product(*map(sorted,pool)):
                if (a,b) not in tested:
                    tested.add((a,b))
                    ans = fix(D,{0:a,j:b})
                    if ans is not None:
                        return 'high success',ans
            for h,T in enumerate(F):
                for u in sorted({index[h//2][v][0] for v in (I,K)[h//2]}):
                    ans = visit(F[:h]+(T | {u},)+F[h+1:])
                    if ans is not None:
                        return ans
            return None
        ans = visit((frozenset(),)*4)
        return ans if ans is not None else ('high',pool)

    def node(D):
        cols = set(dummy)
        for j in range(1,t):
            kind, data = classify(D[0],D[j],D,j)
            stats[kind] += 1
            if kind == 'low':
                cols.update(data)
            elif kind == 'split':
                F,live = data
                branches = set()
                for a,T in enumerate(F):
                    i = (0,j)[a//2]
                    smaller = tuple(e for e in D[i] if not outside(T,e[0]))
                    if smaller:
                        branches.add(D[:i]+(smaller,)+D[i+1:])
                branches.add((tuple(live[0]),)+D[1:j]+(tuple(live[1]),)+D[j+1:])
                for child in sorted(branches,key=lambda c:sum(map(len,c))):
                    assert child != D
                    ans = node(child)
                    if ans is not None:
                        return ans
                return None
            elif kind == 'high success':
                return data

        # A two-factor representative search, using only rank tests.
        @lru_cache(None)
        def rank(Y):
            return len(basis(Y,cols)[0])

        @lru_cache(None)
        def search(I,Y):
            for u,v in D[0]:
                if not outside(I,u) or rank(Y | {v}) == rank(Y):
                    continue
                stats['single'] += 1
                return (fix(D,{0:(u,v)}) or search(I | {u},Y)
                        or search(I,Y | {v}))
            return None
        return search(frozenset(),frozenset())

    return node(lists)


def brute(U,H,lists):
    """Direct vertex recursion with no rank or matching oracle."""
    V = frozenset(U) | frozenset(H)
    @lru_cache(None)
    def visit(S,free):
        if not S:
            return not free
        a = min(S)
        G = U if a in U else H
        for b in G[a]:
            if b in S and visit(S-{a,b},free):
                return True
        return any(visit(S-{x,y},free-{i}) for i in free for x,y in lists[i]
                   if a in (x,y) and x in S and y in S)
    return visit(V,frozenset(range(len(lists))))


def bvn_small(G):
    """A nonsplitting 2-factor exists iff some vertex parts are odd cycles
    and all remaining vertices admit a perfect matching."""
    @lru_cache(None)
    def cycle(S):
        a = min(S)
        def walk(u,left):
            if not left:
                return G.has_edge(u,a)
            return any(walk(v,left-{v}) for v in left if G.has_edge(u,v))
        return walk(a,S-{a})

    @lru_cache(None)
    def rec(S):
        if not S:
            return True
        a = min(S)
        if any(rec(S-{v,a}) for v in G[a] if v in S):
            return True
        for k in range(2,len(S),2):
            for t in combinations(S-{a},k):
                P = frozenset(t) | {a}
                if cycle(P) and rec(S-P):
                    return True
        return False
    V = frozenset(G)
    for k in range(3,len(G)-2,2):
        for C in combinations(G,k):
            P = frozenset(C)
            if cycle(P) and rec(V-P):
                return False
    return True


def totals(G,b,c):
    """Reduced totals -> witness. Integer heights b, integer reduced costs c.
    Simple BvN graph, no strict drop into a negative vertex (Section 6).
    c is indexed by sorted endpoints. May have negative heights.
    """
    from repairpairs import Exposure, retain
    D = sum(b[x] for x in G)
    edges = sorted(tuple(sorted(e)) for e in G.edges)
    for x,y in edges:
        s = b[x]+b[y]
        if not (0 <= c[x,y] <= s) or (s and min(b[x],b[y]) < 0):
            raise ValueError('invalid height certificate')
    if D < 0:
        return {}
    U = nx.empty_graph([x for x in G if b[x]])
    H = nx.empty_graph([x for x in G if not b[x]])
    pairs,cross = {},{}
    for x,y in edges:
        s = b[x]+b[y]
        if s == 0:
            (U if b[x] else H).add_edge(x,y)
        elif s <= D:
            if x in U and y in U:
                pairs.setdefault(c[x,y],[]).append((x,y))
            else:
                cross.setdefault(c[x,y],[]).append((x,y) if x in U else (y,x))
    M = Exposure(U)
    if M.nu != sum(b[x]<0 for x in U) or M.r > D:
        return {}
    kept = {k:retain(M,L,1) for k,L in pairs.items()}
    result = {}
    for p in range(M.r//2+1):
        t = M.r-2*p
        for keys in product(sorted(kept),repeat=p):
            for marks in product(*(kept[k] for k in keys)):
                X = frozenset(v for e in marks for v in e)
                if len(X) != 2*p or not M.independent(X):
                    continue
                R = without(U,X)
                for costs in product(sorted(cross),repeat=t):
                    q = sum(keys)+sum(costs)
                    if q in result or q>D:
                        continue
                    ans = solve(R,H,[[(x,y) for x,y in cross[k] if x in R]
                                     for k in costs])
                    if ans is not None:
                        P,A,B = ans
                        result[q] = marks+P+A+B
    return result


def test_totals(stats):
    rng = Random(9283)
    # Include both kinds of strict edges (+/+, +/0, with unequal heights).
    def check(G,b):
        if not nx.is_bipartite(G) and not bvn_small(G):
            return
        c = {tuple(sorted((x,y))):rng.randrange(1+b[x]+b[y]) for x,y in G.edges}
        def enum(S):
            if not S:
                return {0}
            u = min(S)
            return {c[u,v]+z for v in G[u] if v in S
                    for z in enum(S-{u,v})}
        out = totals(G,b,c)
        assert set(out) == enum(set(G))
        for q,M in out.items():
            assert sorted(v for e in M for v in e) == sorted(G)
            assert sum(c[tuple(sorted(e))] for e in M) == q
            if any(b[x]>0 and b[y]>0 for x,y in M) and any(
                    (b[x]==0) != (b[y]==0) for x,y in M):
                stats['mixed witnesses'] += 1
        stats['weighted'] += 1

    for _ in range(160):
        b = rng.choice(([1,1,1,0,0,0], [1,1,1,1,-1,2,0,0],
                        [1,1,1,-1,0,0], [2,2,-2,0], [0,0,0,0]))
        G = nx.empty_graph(len(b))
        G.add_edges_from((x,y) for x,y in combinations(G,2)
                         if (b[x]+b[y]==0 or min(b[x],b[y])>=0)
                         and rng.random()<0.45)
        check(G,b)
    assert stats['mixed witnesses']


def test():
    rng = Random(4972)
    stats = Counter()
    def check(U,H,L,known=False):
        G = nx.compose(U,H)
        for A in L:
            G.add_edges_from(A)
        if not known and not nx.is_bipartite(G) and not bvn_small(G):
            stats['outside promise'] += 1
            return
        stats['bipartite' if nx.is_bipartite(G) else 'nonbipartite'] += 1
        ans = solve(U,H,L,stats)
        assert (ans is not None) == brute(U,H,L)
        if ans is not None:
            P,A,B = ans
            assert len(P) == len(L) and all(e in D for e,D in zip(P,L))
            assert all(U.has_edge(*e) for e in A) and all(H.has_edge(*e) for e in B)
            assert sorted(v for e in P+A+B for v in e) == sorted(G)
        return ans

    # Two distinct failing classes are possible, even with every edge live.
    U = nx.empty_graph([0,7])
    H = nx.path_graph(range(1,7))
    L = [[(0,1),(7,6),(7,2)],[(0,4),(7,3)]]
    assert check(U,H,L) is None
    G = nx.compose(U,H)
    G.add_edges_from(L[0]+L[1])
    assert bvn_small(G)
    assert pm(without(H,[1,4])) and pm(without(H,[6,3]))
    assert all(pm(without(G,e)) for e in G.edges)

    # All two-slot lists on an isolated upper pair and a two-vertex lower side.
    E = list(product([0,1],[2,3]))
    for mask in range(256):
        L = [[e for j,e in enumerate(E) if mask & (1 << (4*i+j))] for i in range(2)]
        check(nx.empty_graph(2),nx.empty_graph([2,3]),L,True)
    for _ in range(330):
        t = rng.choice([1,2,3,4])
        a = rng.randrange(2)
        U = nx.empty_graph(t+2*a)
        if a:
            U.add_edges_from((0,i) for i in range(1,len(U)))
        V = list(range(len(U),len(U)+t+2*rng.randrange(3)))
        if len(U)+len(V)>10:
            V = V[:-2]
        H = nx.empty_graph(V)
        H.add_edges_from(e for e in combinations(V,2) if rng.random()<0.32)
        L = [[e for e in product(U,V) if rng.random()<0.25] for _ in range(t)]
        check(U,H,L)

    # Bipartite stress cases. The lower graph has a perfect matching.
    for t in (2,4,6):
        U = nx.empty_graph(t)
        H = nx.Graph()
        H.add_edges_from((t+2*i,t+2*i+1) for i in range(t+3))
        L = [[(u,v) for u,v in product(U,H) if (u-v)%2 == 0
              and rng.random()<0.65] for _ in range(t)]
        assert check(U,H,L,True)
    assert all(stats[x] for x in ('high','low','split','single','high success'))
    test_totals(stats)
    print(dict(stats))


if __name__ == '__main__':
    test()
