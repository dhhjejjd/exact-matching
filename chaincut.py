"""Finite implementation for chaincut.md, with chordclosure.py and NetworkX.
Uses a grid for the block counts. Vertex and label search use iterative compression.
A label is (red_bit, tuple_of_parts). Red labels have exactly two parts.
"""
from collections import Counter
from itertools import combinations, product
from random import Random

import networkx as nx

from chordclosure import BLUE, all_matchings, extremum, interpolate, mates, pair, weight

stats = Counter()


def edges(parts):
    return {pair(x,y) for A,B in combinations(parts,2) for x in A for y in B}


def graph(V, E):
    G = nx.Graph()
    G.add_nodes_from(V)
    G.add_edges_from(E)
    return G


def oct_set(G, removable, k):
    """Delete <=k permitted vertices to make G bipartite."""
    if k < 0:
        return None
    present = set(G)-removable
    if not nx.is_bipartite(G.subgraph(present)):
        return None
    saved = set()
    for v in sorted(removable):
        present.add(v)
        saved.add(v)
        H = G.subgraph(present)
        if nx.is_bipartite(H):
            saved = set()
            continue
        if len(saved) <= k:
            continue
        stats['compress'] += 1
        clean = present-saved
        base = nx.bipartite.color(G.subgraph(clean))
        for assignment in product((0,1,2), repeat=len(saved)):
            colors = dict(zip(sorted(saved), assignment))
            gone = {x for x in saved if colors[x] == 2}
            if len(gone) > k or any(colors[x] == colors[y] != 2
                                    for x,y in G.subgraph(saved).edges):
                continue
            inf = k+1
            F = nx.DiGraph()
            S,T = 's','t'
            F.add_nodes_from([S,T])
            for u in clean:
                F.add_edge((u,0),(u,1),capacity=1 if u in removable else inf)
                for x in G[u]:
                    if x in clean:
                        F.add_edge((u,1),(x,0),capacity=inf)
                    elif x in saved-gone:
                        flip = 1 ^ colors[x] ^ base[u]
                        if flip == 0:
                            F.add_edge(S,(u,0),capacity=inf)
                        else:
                            F.add_edge((u,1),T,capacity=inf)
            value,(left,right) = nx.minimum_cut(F,S,T)
            if value <= k-len(gone):
                saved = gone | {u for u in clean if (u,0) in left and (u,1) in right}
                assert nx.is_bipartite(G.subgraph(present-saved))
                break
        else:
            return None
    return saved


def obstruction(V, R):
    for e,f in combinations(sorted(R),2):
        if set(e).isdisjoint(f) and not any(pair(x,y) in R for x in e for y in f):
            return [e,f]
    G = graph(V,R)
    if not nx.is_bipartite(G):
        for size in (3,5):
            for U in combinations(sorted(V),size):
                H = G.subgraph(U)
                if len(H.edges) == size and all(H.degree(v) == 2 for v in U):
                    return [pair(x,y) for x,y in H.edges]
        raise AssertionError('missing short odd cycle')
    return None


def vertex_search(V, R, blue, k):
    if k < 0:
        return None
    bad = obstruction(V,R)
    if bad is None:
        return oct_set(graph(V,R|blue), V, k)
    for x in sorted(set().union(*bad)):
        X = vertex_search(V-{x}, {e for e in R if x not in e},
                          {e for e in blue if x not in e}, k-1)
        if X is not None:
            return X | {x}
    return None


def label_search(n, labels, live, k):
    """Return the cut, the direct red chain, and the labels reserved for splitting."""
    if k < 0:
        return None
    V = set(range(n))
    for i in sorted(live):
        if len(labels[i][1]) > 2:
            assert not labels[i][0]
            return label_search(n,labels,live-{i},k-1)
    R = {}
    for i in sorted(live):
        red,parts = labels[i]
        if red:
            for e in edges(parts):
                R[e] = i
    bad = obstruction(V,set(R))
    if bad:
        for i in sorted({R[e] for e in bad}):
            found = label_search(n,labels,live-{i},k-1)
            if found is not None:
                return found
        return None

    old = nx.bipartite.color(graph(V,R))
    H = graph(range(n+1), [])
    anchor = n
    removable = set()
    def parity(x,y,b):
        if b:
            H.add_edge(x,y)
        else:
            aux = ('mid',x,y)
            H.add_edges_from([(x,aux),(aux,y)])
    for i in sorted(live):
        red,(L,U) = labels[i]
        c = n+1+i
        removable.add(c)
        for v in L:
            parity(c,v,0)
        for v in U:
            parity(c,v,1)
        if red:
            parity(c,anchor,old[next(iter(L))])
    lost = oct_set(H,removable,k)
    if lost is None:
        return None
    coloring = nx.bipartite.color(H.subgraph(set(H)-lost))
    side = {v:coloring[v] for v in V}
    kept = {i for i in live if n+1+i not in lost}
    active = set()
    for i in kept:
        if labels[i][0]:
            active.update(*labels[i][1])
    chain = {e for e in R if set(e) <= active}
    assert not obstruction(V,chain) and all(side[x] != side[y] for x,y in chain)
    for i in kept:
        assert all(side[x] != side[y] for x,y in edges(labels[i][1]))
    return side,chain,set(range(len(labels)))-kept


def split(n, labels, side, chain, special):
    R = {e:set() for e in combinations(range(n),2)}
    for e in chain:
        R[e].add(0)
    extra = []
    for i,(red,parts) in enumerate(labels):
        if not red:
            for x,y in edges(parts):
                if side[x] != side[y]:
                    R[x,y].add(BLUE)
        if i not in special:
            continue
        if red:
            L,U = parts
            for a,b in product(range(2),repeat=2):
                X = {x for x in L if side[x] == a}
                Y = {x for x in U if side[x] == b}
                if X and Y:
                    extra.append((1,(X,Y)))
        else:
            for a in range(2):
                groups = [{x for x in part if side[x] == a} for part in parts]
                groups = [X for X in groups if X]
                if len(groups) > 1:
                    extra.append((0,groups))
    return R, extra


def grid(n, side, R, extra, k):
    def limit(parts):
        p = sum(map(len,parts))
        return min(p//2,p-max(map(len,parts)))
    domains = [range(limit(parts)+1) for _,parts in extra]
    for counts in product(*domains):
        shift = sum(t*red for t,(red,_) in zip(counts,extra))
        if sum(counts) > n//2 or not (0 <= k-shift <= n//2-sum(counts)):
            continue
        A = dict(R)
        colors = dict(side)
        recover = []
        for t,(red,parts) in zip(counts,extra):
            slots = []
            for X in parts:
                for _ in range(t):
                    u = len(colors)
                    colors[u] = 1-side[next(iter(X))]
                    slots.append(u)
                    for x in X:
                        A[x,u] = {BLUE}
            for _ in range((len(parts)-2)*t):
                z = len(colors)
                colors[z] = 1-colors[slots[0]]
                for u in slots:
                    A[u,z] = {BLUE}
            recover.append((red,t,slots))
        m = len(colors)
        assert all(colors[x] != colors[y] for (x,y),C in A.items() if C)
        if sum(colors.values())*2 != m:
            continue
        P = extremum(m,A,False)
        if P is None or weight(P) > k-shift:
            continue
        Q = extremum(m,A,True)
        if weight(Q) < k-shift:
            continue
        M,bad = interpolate(P,Q,k-shift,A,set())
        assert bad is None
        mate = mates(M)
        out = {e:h for e,h in M.items() if max(e) < n}
        for red,t,slots in recover:
            ends = [mate[u] for u in slots if mate[u] < n]
            assert len(ends) == 2*t
            for a,b in zip(ends[:t],ends[t:]):
                out[pair(a,b)] = 0 if red else BLUE
        return out
    return None


def prepare(n, labels, vertex=False):
    V = set(range(n))
    if vertex:
        R,blue = set(),set()
        for red,parts in labels:
            (R if red else blue).update(edges(parts))
        for k in range(n+1):
            X = vertex_search(V,R,blue,k)
            if X is not None:
                break
        side = nx.bipartite.color(graph(V-X,{e for e in R|blue if X.isdisjoint(e)}))
        side.update({x:0 for x in X})
        chain = {e for e in R if X.isdisjoint(e)}
        labels = [(0,({x},{y})) for x,y in blue if X.isdisjoint((x,y))]
        special = set()
        for x in sorted(X):
            for red,F in enumerate((blue,R)):
                Y = {y for y in V-{x} if pair(x,y) in F}
                if Y:
                    special.add(len(labels))
                    labels.append((red,({x},Y)))
    else:
        for k in range(len(labels)+1):
            found = label_search(n,labels,set(range(len(labels))),k)
            if found is not None:
                side,chain,special = found
                break
    return k, side, *split(n,labels,side,chain,special)


def test():
    rng = Random(90131)
    for q in range(6):
        distributions = [v for v in product(range(q+1),repeat=3) if sum(v) == q]
        for x,y in product(distributions, repeat=2):
            L = [i for i,c in enumerate(x) for _ in range(c)]
            U = [i for i,c in enumerate(y) for _ in range(c)]
            G = graph(range(2*q), [(i,q+j) for i,j in product(range(q),repeat=2)
                                    if L[i] != U[j]])
            assert (len(nx.max_weight_matching(G,maxcardinality=True)) == q) == all(
                a+b <= q for a,b in zip(x,y))
            stats['Hall tests'] += 1
    # Compare restricted odd-cycle transversal directly with deletions.
    for _ in range(100):
        V = set(range(8))
        rem = {v for v in V if rng.randrange(3)}
        G = graph(V,[e for e in combinations(range(8),2) if rng.random() < 0.39])
        opt = next((j for j in range(len(rem)+1)
                    if any(nx.is_bipartite(G.subgraph(V-set(X)))
                           for X in combinations(rem,j))), len(rem)+1)
        for k in range(len(rem)+1):
            X = oct_set(G,rem,k)
            assert (X is not None) == (k >= opt)
            if X is not None:
                assert X <= rem and len(X) <= k and nx.is_bipartite(G.subgraph(V-X))
            stats['OCT tests'] += 1
    def check(n, labels, both=True):
        R = {e:set() for e in combinations(range(n),2)}
        for red,parts in labels:
            for e in edges(parts):
                R[e].add(0 if red else BLUE)
        truth = {weight(P) for P in all_matchings(set(range(n)),R)}
        for vertex in ([True,False] if both else [False]):
            cost, side, direct, extra = prepare(n, labels, vertex)
            stats['max budget'] = max(stats['max budget'],cost)
            for k in range(n//2+1):
                out = grid(n,side,direct,extra,k)
                assert (out is not None) == (k in truth)
                if out is not None:
                    assert sorted(v for e in out for v in e) == list(range(n))
                    assert all(h in R[e] for e,h in out.items()) and weight(out) == k
                stats['target tests'] += 1

    E = list(combinations(range(4),2))
    for states in product(range(3),repeat=6):
        check(4, [(s-1,({x},{y})) for (x,y),s in zip(E,states) if s])
    for _ in range(55):
        n = rng.choice([6,8])
        L = []
        for j in range(rng.randint(2,5)):
            red = rng.randrange(2)
            p = 2 if red else rng.randint(2,4)
            elems = rng.sample(range(n),rng.randint(p,min(n,p+2)))
            L.append((red,tuple(set(elems[i::p]) for i in range(p))))
        check(n,L)
    check(12, [(1,({i},set(range(6+i,12)))) for i in range(6)] +
          [(0,({0,1},{2,3},{4,5})), (0,({6,7},{8,9},{10,11}))],False)
    # Test the chain and both nonbipartite clique labels together.
    m = 12
    h = m//2
    N = m+h
    labels = [(1,({i},set(range(N+i,N+m)))) for i in range(m)]
    labels += [(0,({i},set(range(N,N+i)))) for i in range(1,m)]
    labels += [(0,(set(range(m,N)),set(range(N,2*N)))),
               (0,(set(range(m)),set(range(N+m,2*N))))]
    labels += [(0,tuple({v} for v in range(x,x+h))) for x in (m,N+m)]
    cost,side,R,extra = prepare(2*N,labels)
    assert cost == 2
    for k in range(N+1):
        M = grid(2*N,side,R,extra,k)
        assert (M is not None) == (k <= m)
        if M is not None:
            assert sorted(v for e in M for v in e) == list(range(2*N))
            assert weight(M) == k
            assert all(any(e in edges(groups) and red == int(color >= 0)
                           for red,groups in labels) for e,color in M.items())
        stats['family tests'] += 1
    print(dict(stats))


if __name__ == '__main__':
    test()
