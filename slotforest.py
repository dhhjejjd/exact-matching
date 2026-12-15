"""Arbitrary submatrix rank for treegap.py. Requires slotpivot.py and NetworkX."""
from functools import lru_cache
import networkx as nx
from slotpivot import even_paths


def intersection(tokens, independent):
    # Partition by actual column vs linear independence.
    chosen = set()
    while True:
        owner = {x[0]: x for x in chosen}
        outside = tokens - chosen
        queue = [x for x in outside if x[0] not in owner]
        parent = dict.fromkeys(queue)
        for x in queue:
            if x in chosen:
                nxt = [y for y in outside if y[0] == x[0]]
            elif independent(chosen | {x}):
                while x is not None:
                    chosen.symmetric_difference_update({x})
                    x = parent[x]
                break
            else:
                nxt = [y for y in chosen if independent((chosen-{y}) | {x})]
            for y in nxt:
                if y not in parent:
                    queue.append(y)
                    parent[y] = x
        else:
            return len(chosen)


def numeric(S,R,C,n):
    """Exact integer column test after simultaneous specialization."""
    from math import gcd
    pivots = {}
    for j in sorted(C):
        v = {}
        for i in S[j]:
            if i in R:
                k = min(i,j)
                power = 0 if max(i,j)<n else 2*n*n*k+k*k+1
                v[i] = (1 if i>j else -1) << (2*power)
        while v:
            i = min(v)
            if i not in pivots:
                pivots[i] = v
                break
            w = pivots[i]
            a,b = v[i],w[i]
            u = {k:b*v.get(k,0)-a*w.get(k,0) for k in v.keys()|w.keys()}
            d = gcd(*u.values())
            v = {k:z//d for k,z in u.items() if z}
        else:
            return False
    return True


def oracle(G, low, high, vertices, edges, constant=True, integer=False):
    """G simple on 0..n-1. All four selections are sets, edges as pairs."""
    n = len(G)
    F = nx.Graph()
    F.add_nodes_from(G)
    F.add_edges_from(edges)
    S = nx.Graph()
    S.add_nodes_from(G)
    apex = {}
    rows = set(low)
    for T in nx.connected_components(F):
        if T <= high and nx.is_tree(F.subgraph(T)):
            h = n+min(T)
            rows.add(h)
            S.add_edges_from(F.subgraph(T).edges())
            for i in T:
                apex[i] = h
                S.add_edge(i,h)

    # (actual column, unit vector?, vector index). -1 is the constant.
    tokens = {(j,False,j) for j in vertices}
    for i in low:
        for j in G[i]:
            if j in vertices and not S.has_edge(i,j):
                tokens.add((j,True,i))
        if constant:
            tokens.add((-1,False,apex[i]) if i in apex else (-1,True,i))

    @lru_cache(None)
    def full(R,C):
        if len(C)>len(R):
            return False
        if integer:
            return numeric(S,R,C,n)
        # Extend a nonsingular minor one requested column at a time.
        I,J = set(),set()
        for j in sorted(C):
            for i in sorted(R-I):
                A,B = I|{i},J|{j}
                if even_paths(S,A-B,B-A,A&B):
                    I,J = A,B
                    break
            else:
                return False
        return True

    def independent(X):
        U = frozenset(i for _,unit,i in X if unit)
        C = frozenset(i for _,unit,i in X if not unit)
        return len(U)+len(C)==len(X) and full(frozenset(rows-U),C)

    return len(high)-len(set(apex.values())) + intersection(tokens,independent)


def exact(rows,cols):
    """Direct signed exterior expansion, retaining coefficient multiplicities."""
    from collections import Counter
    states = Counter({(0,()):1})
    for row in rows:
        nxt = Counter()
        for (mask,m),v in states.items():
            if not v:
                continue
            for j,x in row.items():
                if j not in cols or mask & (1<<j):
                    continue
                sign = (-1)**((mask>>j).bit_count())
                nxt[mask|(1<<j),tuple(sorted(m+(x,)))] += sign*v
        if any(nxt.values()):
            states = nxt
    return next(iter(states))[0].bit_count()


def check(G,rsel,csel):
    from treegap import matrix
    n = len(G)
    rows = matrix(G)
    low = {i for i in G if rsel>>i&1}
    high = {i for i in G if rsel>>(i+n)&1}
    V = {i for i in G if csel>>(1+i)&1}
    E = {e for k,e in enumerate(G.edges()) if csel>>(1+n+k)&1}
    cols = {j for j in range(n+1+len(G.edges())) if csel>>j&1}
    expected = exact([row for i,row in enumerate(rows) if rsel>>i&1],cols)
    got = oracle(G,low,high,V,E,bool(csel&1))
    assert expected==got,(list(G.edges()),rsel,csel,expected,got)
    assert oracle(G,low,high,V,E,bool(csel&1),integer=True)==expected


if __name__ == '__main__':
    from random import Random
    rng = Random(451)
    count = 0
    for G in nx.graph_atlas_g():
        n = len(G)
        if not 1<=n<=6:
            continue
        r,c = 1<<(2*n),1<<(1+n+len(G.edges()))
        if n<=3:
            for i in range(r):
                for j in range(c):
                    check(G,i,j)
                    count += 1
        else:
            for t in range(24):
                check(G,r-1 if t%3==0 else rng.randrange(r),rng.randrange(c))
                count += 1
    for k in range(1,5):
        G = nx.path_graph(2*k)
        check(G,(1<<(4*k))-1,(1<<(4*k))-1)
        count += 1
    print('exact signed rank comparisons',count)
