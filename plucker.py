"""Bounds for the constant row rank of a mixed inverse. See plucker.md."""
from functools import lru_cache
from random import Random
import networkx as nx
from pencil import certified_factor, symbolic, extrema, pm


def bounds(G,X,Y,shift=None,weight=None):
    V,X,Y = map(frozenset,(G,X,Y))
    if weight is not None and sorted(weight.values())!=[3**i for i in range(G.size())]:
        raise ValueError("supply distinct powers of three from 1 to 3^(m-1)")
    # Tails exactly V-J, heads allowed outside S and required outside U.
    def opt(J,U,S,edge,head):
        R = V-J
        arcs = [(u,v) for u in R for v in G[u] if v not in S]
        cost = [edge(u,v)+head.get(v,0) for u,v in arcs]
        bonus = 1+2*len(G)*max(map(abs,cost),default=0)
        profit = [bonus*(1+int(v not in U))-c for (_,v),c in zip(arcs,cost)]
        value = bonus*(len(R)+len(V-U))-certified_factor(G,arcs,profit)
        return value if 2*value<bonus else float('inf')

    def red(u,v):
        return G[u][v]['red']
    empty = frozenset()
    I,J = empty,empty
    for x in sorted(X):
        for y in sorted(Y-J):
            if opt(J|{y},I|{x},empty,red,{})<float('inf'):
                I,J = I|{x},J|{y}
                break
    if not I:
        return set(),0
    a = opt(J,X,empty,red,{})
    b = -opt(J,X,empty,lambda u,v:-red(u,v),{})
    upper = min(len(X),len(I)+b-a)
    # In an isotropic chart, drop the common full Pfaffian.
    iso = all(not pm(G.subgraph(V-{u,v})) for u in J for v in J if u<v)
    if iso:
        H = G.subgraph(V-J).copy()
        for k in range(len(I)):
            for x in X-J:
                H.add_edge(('dummy',k),x,red=0)
        lo,hi = extrema(H)
        upper = min(upper,len(I)+hi-lo)

    def interval(U):
        if iso:
            if U&J or not pm(G.subgraph(V-U-J)):
                return empty
            lo,hi = extrema(G.subgraph(V-U-J))
        else:
            lo = opt(J,U,empty,red,{})
            if lo==float('inf'):
                return empty
            hi = -opt(J,U,empty,lambda u,v:-red(u,v),{})
        return set(range(lo,hi+1))
    base = interval(I)
    slots = nx.Graph()
    for x in X-I:
        for i in I:
            degrees = interval((I-{i})|{x})
            if degrees:
                for k in (base|degrees)-{min(base)}:
                    slots.add_edge(x,(i,k))
    upper = min(upper,len(I)+len(nx.max_weight_matching(slots,maxcardinality=True)))
    p = {i:(shift or {}).get(i,0) for i in I}
    def lift(u,v):
        return weight[tuple(sorted((u,v)))] if weight else red(u,v)

    @lru_cache(None)
    def exact(U):
        return opt(J,U,empty,lift,{})

    groups = {}
    for x in sorted(X-I):
        costs = [(exact((I-{i})|{x})+p[i],i) for i in sorted(I)]
        best,i = min(costs)
        if best==float('inf'):
            continue
        if weight:
            # A tied minimum makes this row unusable for this simple lift.
            if sum(c==best for c,_ in costs)>1:
                continue
            # Recover red degree of the unique minimum multiset.
            def scaled(u,v):
                return (len(V)+1)*lift(u,v)+red(u,v)
            def degree(U):
                return opt(J,U,empty,scaled,{})-(len(V)+1)*exact(U)
            delta = degree((I-{i})|{x})-degree(I)
            if delta:
                groups.setdefault((i,delta),set()).add(x)
        else:
            groups.setdefault(best-exact(I),set()).add(x)
    keep = set(I)
    if weight:
        # Caller supplies isolating weights (e.g. distinct powers of three).
        keep.update(min(S) for S in groups.values())
    else:
        for j,S in groups.items():
            fixed = {i for i in I if p[i]==j}
            chosen = set()
            for x in sorted(S):
                R = chosen|{x}
                cost = opt(J,I|R,R|fixed,red,p)
                if cost==exact(I)+j*len(R):
                    chosen.add(x)
            keep.update(chosen)
    return keep,upper


if __name__=='__main__':
    rng = Random(207)
    cases = 0
    for n in (4,6,8):
        for _ in range(14):
            G = nx.Graph()
            G.add_nodes_from(range(n))
            for u in G:
                for v in range(u+1,n):
                    if u//2==v//2 or rng.randrange(4)==0:
                        G.add_edge(u,v,red=rng.randrange(2))
            X,Y = ({u for u in G if rng.randrange(3)} for _ in range(2))
            h = symbolic(G,Y,set(G)-X)
            weights = {e:3**k for k,e in enumerate(G.edges)}
            for p,w in [(None,None),({i:i%3-1 for i in G},None),(None,weights)]:
                S,U = bounds(G,X,Y,p,w)
                assert S<=X and len(S)<=h<=U
                assert symbolic(G,Y,set(G)-S)==len(S)
                cases += 1
    print(cases,'signed comparisons')
    for n in (3,4,5):
        G = nx.Graph()
        for i in range(2*n):
            G.add_edge(i,(i+1)%(2*n),red=i%2)
        S,U = bounds(G,{1,2*n-1},{0})
        assert len(S)==U==2
    for red,want in [({0,6,8,9},2),({1,2,6,7,10},3)]:
        G = nx.Graph()
        for k,e in enumerate('01 02 04 05 12 14 15 23 25 34 45'.split()):
            G.add_edge(*map(int,e),red=int(k in red))
        for w in [None,{e:3**i for i,e in enumerate(sorted(tuple(sorted(e)) for e in G.edges))}]:
            S,U = bounds(G,{0,3,4,5},{0},weight=w)
            print('axes',want,'lift' if w else 'red',sorted(S),U)
            assert len(S)<=want==U
            if w:
                assert len(S)==want
    G = nx.complete_graph(4)
    nx.set_edge_attributes(G,0,'red')
    for i in range(4):
        G.add_edge(4+i,4+(i+1)%4,red=i%2)
    assert bounds(G,{1,2,3},{0})==({1},3)
    assert symbolic(G,{0},set(G)-{1,2,3})==1
    print('common factor gap verified')

