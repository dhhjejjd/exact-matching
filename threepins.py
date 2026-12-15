"""Exact small-instance checker for threepins.md. Python 3.10+, NetworkX.
The min-max formula below enumerates row subspaces. For polynomial time
per oracle query the proof uses Hirai-Iwamasa instead.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb
from random import Random

import networkx as nx

ALL = 4
DIMS = (0,1,1,1,2)


def meet(a,b):
    if a==ALL or a==b:
        return b
    return a if b==ALL else 0


def size(G):
    return len(nx.max_weight_matching(G,maxcardinality=True))


def exposure(H):
    """Gallai-Edmonds presentation. Vertices off D are loops."""
    nu = size(H)
    D = {i for i in H if size(H.subgraph(set(H)-{i})) == nu}
    A = sorted({i for v in D for i in H[v]} - D)
    blocks = list(nx.connected_components(H.subgraph(D)))
    index = {x:j for j,B in enumerate(blocks) for x in B}
    rows = [{index[v] for v in H[u] if v in D} for u in A]
    assert len(blocks)-len(A)==len(H)-2*nu
    return Pins(len(blocks),rows),index


class Pins:
    def __init__(self,n,rows):
        self.n = n
        self.rows = rows
        self.r = n-len(rows)  # presentation has full row rank
        self.maps = []
        self.cache = {}
        self.ranks = {}
        # Each choice of row spaces puts a cap on every column space.
        for Y in product(range(5),repeat=len(rows)):
            caps = [ALL]*n
            for y,N in zip(Y,rows):
                for j in N:
                    caps[j] = meet(caps[j],y)
            self.maps.append((tuple(caps),sum(DIMS[y] for y in Y)))

    def profile(self,P):
        if P not in self.cache:
            best = -1
            for caps,cost in self.maps:
                U = tuple(meet(a,b) for a,b in zip(P,caps))
                value = sum(DIMS[u] for u in U)-cost
                if value > best:
                    best,forced = value,U
                elif value == best:
                    forced = tuple(meet(a,b) for a,b in zip(forced,U))
            T = frozenset(j for j,a in enumerate(forced) if a)
            self.cache[P] = (best,forced,T)
        return self.cache[P]

    def scalar_nullity(self,T):
        if T not in self.ranks:
            G = nx.Graph()
            G.add_edges_from(((0,i),(1,v)) for i,N in enumerate(self.rows) for v in T & N)
            self.ranks[T] = len(T)-size(G)
        return self.ranks[T]

    def separates(self,P,x,y):
        if x==y:
            return False
        _,forced,T = self.profile(P)
        if x not in T or y not in T:
            return False
        if forced[x] == forced[y] != ALL:
            return False
        return self.scalar_nullity(T)-self.scalar_nullity(T-{x,y})==2

    def accept(self,old,x,y,h):
        @lru_cache(None)
        def search(state):
            if not all(self.separates(P,x,y) for P in state):
                return False
            for u,v in old:
                if not all(self.separates(P,u,v) for P in state):
                    continue
                for i,P in enumerate(state):
                    for a,b in [(0,ALL),(ALL,0),(1,1),(2,2),(3,3)]:
                        Q = list(P)
                        Q[u],Q[v] = meet(P[u],a),meet(P[v],b)
                        Q = tuple(Q)
                        assert self.profile(Q)[0] < self.profile(P)[0]
                        if search(state[:i]+(Q,)+state[i+1:]):
                            return True
                return False
            return True
        return search(((ALL,)*self.n,)*h)

    def retain(self,pairs,t=3):
        assert t>=1
        h=(t+2)//3
        kept = []
        for x,y in pairs:
            if self.accept(kept,x,y,h):
                kept.append((x,y))
        assert len(kept)<=comb(comb(self.r,2)+h-1,h)
        return tuple(kept)


def reduce_list(H,edges,t=3):
    oracle,block = exposure(H)
    first = {}
    for u,v in edges:
        if u in block and v in block and block[u]!=block[v]:
            key = tuple(sorted((block[u],block[v])))
            first.setdefault(key,(u,v))
    return [first[p] for p in oracle.retain(first,t)]


def brute_pm(G):
    if not G:
        return True
    u = min(G)
    return any(brute_pm(G.subgraph(set(G)-{u,v})) for v in G[u])


def truth(H,F,W):
    return any(not W.intersection(e) and brute_pm(H.subgraph(set(H)-W-set(e))) for e in F)


def tests():
    from pairflats import Oracle
    rng = Random(257)
    # Explicit three-class example. The second slot is 01.
    H = nx.empty_graph(12)
    for i in range(3):
        H.add_edges_from((8+i,x) for x in (2+2*i,3+2*i,0,1))
    H.add_edges_from((11,x) for x in (2,4,6,0,1))
    F = [(2,3),(4,5),(6,7),(0,4),(1,5),(2,4)]
    assert not truth(H,F[:-1],{0,1}) and truth(H,F,{0,1})
    assert reduce_list(H,F,3)==F
    # Deliberate violation of the two-class bound.
    assert Oracle(H).retain(F,2)==tuple(F[:-1])
    # Three colors in triangles are actually needed by this context.
    for i,j in combinations(range(3),2):
        removed = {0,1,8+i,8+j,2+2*i,3+2*i,2+2*j,3+2*j}
        assert brute_pm(H.subgraph(set(H)-removed))

    # Parallel directions not prescribed explicitly.
    A = Pins(4,[{0,1,2},{2,3}])
    P = (1,2,ALL,ALL)
    assert A.profile(P)[1]==P and not A.separates(P,2,3)
    assert A.separates(P,0,2)
    B = Pins(3,[{0,1,2}])
    assert not B.separates((1,1,ALL),0,2)
    assert B.separates((1,2,3),0,2)

    # Up to ten vertices give at most three disjoint odd cycles.
    # Check even arbitrary outside vertex sets by adding fictitious
    # disjoint marked edges covering them.
    cases = deleted = secondary = 0
    for _ in range(65):
        n = rng.choice([6,8,10])
        H = nx.empty_graph(n)
        H.add_edges_from((i,j) for i in range(rng.randrange(1,n//2))
                         for j in range(n//2,n) if rng.randrange(3))
        if rng.randrange(2):
            H.add_edges_from([(n-3,n-2),(n-2,n-1),(n-3,n-1)])
        r = n-2*size(H)
        if not r:
            continue
        L = [e for e in combinations(range(n),2) if rng.randrange(3)==0]
        K = reduce_list(H,L)
        K2 = Oracle(H).retain(L,2) if n<=8 else None
        deleted += len(L)-len(K)
        for W in combinations(range(n),r-2):
            expected = truth(H,L,set(W))
            assert expected==truth(H,K,set(W))
            if K2 is not None:
                assert expected==truth(H,K2,set(W))
                secondary += 1
            cases += 1
    for p in (1,2,3):
        E = list(combinations(range(2*p),2))
        assert reduce_list(nx.empty_graph(2*p),E)==E
    # Direct symbolic test of disjoint projections on arbitrary graphs.
    import sympy as sp
    trials = 0
    for i in range(16):
        n = 7
        G = nx.empty_graph(n)
        A = sp.zeros(n)
        for u,v in combinations(range(n),2):
            if rng.randrange(6) == 0:
                G.add_edge(u,v)
                A[u,v] = sp.Symbol(f'a{u}{v}')
                A[v,u] = -A[u,v]
        M = Oracle(G)
        K = sp.Matrix.hstack(*A.nullspace())
        assert K.cols == M.r
        for j in range(12):
            I,J = frozenset(),frozenset()
            for u in range(n):
                if rng.randrange(3)==0:
                    I = M.add(I,u)
                if rng.randrange(3)==0:
                    J = M.add(J,u)
            x,y = rng.sample(range(n),2)
            def images(S):
                return [K[[x,y],:]*w for w in K[sorted(S),:].nullspace()]
            ans = any(sp.cancel(U[0]*V[1]-U[1]*V[0])!=0
                      for U,V in product(images(I),images(J)))
            assert M.separates(I,J,x,y) == ans
            trials += 1
    print('contexts',cases,'discarded pairs',deleted,'two-class',secondary,'symbolic',trials)


if __name__=='__main__':
    tests()
