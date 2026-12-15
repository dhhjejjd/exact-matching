"""Exact paired-row rank by certificates. Python 3.10+, slotforest.py.
Input: n columns, list of pairs. Each pair is a list of (low,high)
column indices, one per independent variable. None denotes absence.
Encode a singleton by an empty second row. Cells may contain sums.
"""
from collections import Counter
from math import gcd
from random import Random
from slotforest import intersection


def dimension(vectors):
    pivots = {}
    for v in vectors:
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in pivots:
                pivots[j] = v
                break
            u = pivots[j]
            v = tuple(u[j]*a-v[j]*b for a,b in zip(v,u))
            d = gcd(*v)
            if d:
                v = tuple(a//d for a in v)
    return len(pivots)


def incidence(n,pairs,S):
    active = 0
    data = {}
    for i,pair in enumerate(pairs):
        L = {k for k,(a,b) in enumerate(pair) if a in S}
        H = {k for k,(a,b) in enumerate(pair) if b in S}
        active += bool(L)+bool(H)
        if L and L==H:
            a,b = pair[min(L)]
            D,U = [],[]
            for k in sorted(L-{min(L)}):
                c,d = pair[k]
                u = tuple(int(j==c)-int(j==a) for j in range(n))
                v = tuple(int(j==d)-int(j==b)-u[j] for j in range(n))
                D.append(v)
                U.append(u)
            data[i] = D,U
    return active,data


def bound(n,pairs,S,P):
    """Polynomial check, using matroid intersection for the transversal."""
    active,data = incidence(n,pairs,S)
    if not P<=data.keys():
        return None
    D = [v for i in P for v in data[i][0]]
    d = dimension(D)
    tokens = {(i,u) for i in P for u in data[i][1]}

    def independent(X):
        return dimension(D+[u for _,u in X])==d+len(X)
    if intersection(tokens,independent)!=len(P):
        return None
    return n-len(S)+active-len(P)+d


def solve(n,pairs):
    best = n
    certificate = set(),set()
    for mask in range(1<<n):
        S = {i for i in range(n) if mask>>i&1}
        active,data = incidence(n,pairs,S)
        keys = list(data)
        if n-len(S)+active-len(keys)>=best:
            continue
        for sub in range(1<<len(keys)):
            if n-len(S)+active-sub.bit_count()>=best:
                continue
            P = {i for j,i in enumerate(keys) if sub>>j&1}
            value = bound(n,pairs,S,P)
            if value is not None and value<best:
                best,certificate = value,(S,P)
    return best,certificate


def signed(pairs):
    states = {(0,()):1}
    for i,pair in enumerate(pairs):
        for side in (0,1):
            nxt = Counter()
            for (mask,mon),value in states.items():
                for k,entry in enumerate(pair):
                    j = entry[side]
                    if j is None or mask>>j&1:
                        continue
                    sign = (-1)**((mask>>j).bit_count())
                    nxt[mask|(1<<j),tuple(sorted(mon+((i,k),)))] += sign*value
            if any(nxt.values()):
                states = {k:v for k,v in nxt.items() if v}
    return next(iter(states))[0].bit_count()


def no_coloop_rank(n,pairs):
    """Promise: if columns are dependent, no row is a coloop."""
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for pair in pairs:
        for a,b in pair:
            G.add_edge(-1 if a is None else a,-1 if b is None else b)
    parts = [C for C in nx.connected_components(G) if -1 not in C]
    best = n
    for mask in range(1<<len(parts)):
        S = set().union(*(C for j,C in enumerate(parts) if mask>>j&1))
        value = bound(n,pairs,S,set(incidence(n,pairs,S)[1]))
        if value is not None:
            best = min(best,value)
    return best


def check(n,pairs):
    r,(S,P) = solve(n,pairs)
    assert bound(n,pairs,S,P)==r==signed(pairs),(n,pairs,r,S,P)
    return r


def transfer(slots,inputs,arcs,exits):
    """Nodes 0..k-1 in topological order. inputs[v] lists slot pairs.
    arcs are (u,v), exits are (v,layer). Returns transfer rank.
    """
    internal = [(v,h) for v in range(len(inputs)) for h in (0,1)
                if (v,h) not in exits]
    pos = {node:slots+i for i,node in enumerate(internal)}
    pairs = [list(row)+[(pos.get((v,0)),pos.get((v,1)))]
             for v,row in enumerate(inputs)]
    for u,v in arcs:
        assert u<v
        pairs[v].append((pos.get((u,0)),pos.get((u,1))))
    return solve(slots+len(pos),pairs)[0]-len(pos)


if __name__=='__main__':
    assert check(4,[[(0,1),(2,3)],[(0,2),(1,3)]])==3
    triangle = [[(i,i+3),((i+1)%3,(i+1)%3+3)] for i in range(3)]
    assert bound(6,triangle,set(range(6)),set(range(3))) is None
    assert check(6,triangle)==6
    assert transfer(4,[[(0,1),(2,3)],[(0,2),(1,3)],[]],
                    [(0,2)],{(1,0),(1,1),(2,0),(2,1)})==3
    rng = Random(657)
    for t in range(1500):
        n = rng.randint(1,7)
        pairs = []
        for i in range(rng.randint(1,4)):
            pair = []
            for k in range(rng.randint(1,4)):
                a,b = rng.randrange(n),rng.randrange(n)
                pair.append((a if rng.randrange(5) else None,
                             b if rng.randrange(5) else None))
            pairs.append(pair)
        check(n,pairs)
        r = signed(pairs)
        if r==n or all(signed(pairs[:i]+[[(None,b) if h==0 else (a,None)
                                           for a,b in pairs[i]]]+pairs[i+1:])==r
                       for i in range(len(pairs)) for h in (0,1)):
            assert no_coloop_rank(n,pairs)==r
    print('rectangle, doubled triangle, 1500 signed comparisons passed')
