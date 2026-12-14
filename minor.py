"""Exact finite checks for minor.md. Python 3 and NetworkX 3.x."""
from collections import Counter
from itertools import combinations,permutations
import networkx as nx


def counts(k):
    # Count visits for each possible ordered triple of distinct nodes.
    D = Counter()
    total = 0
    for C in permutations(range(5),k):
        total += 1
        for i,v in enumerate(C):
            D[C[i-1],v,C[(i+1)%k]] += 1
    assert set(D)==set(permutations(range(5),3))
    return total,D


def triangles():
    # Exhaust every signed K6 after switching all edges at vertex 0 to zero.
    E = list(combinations(range(1,6),2))
    for mask in range(1<<len(E)):
        S = {e for i,e in enumerate(E) if mask>>i&1}
        V = set(range(6))
        while True:
            T = next((t for t in combinations(sorted(V),3)
                      if sum(e in S for e in combinations(t,2))%2),None)
            if T is None:
                break
            V.difference_update(T)
        if V:
            r = min(V)
            p = {i:int((r,i) in S) for i in V}
            for i,j in combinations(sorted(V),2):
                assert (p[i]^p[j])==int((i,j) in S)


def layers(r,w=66):
    G = nx.Graph()
    for i in range(2*r):
        G.add_edges_from(((i,u),(i+1,v)) for u in range(w) for v in range(w))
    G.add_edge((0,0),(2*r,0))
    assert 2*G.number_of_edges()<264*len(G)
    trees = [{(0,i),(1,i)} for i in range(w)]
    assert len(set.union(*trees))==2*w
    assert all(nx.is_connected(G.subgraph(t)) for t in trees)
    assert all(any(G.has_edge(x,y) for x in a for y in b)
               for a,b in combinations(trees,2))
    G.remove_edge((0,0),(2*r,0))
    assert nx.is_bipartite(G) and nx.shortest_path_length(G,(0,0),(2*r,0))==2*r
    print('K66 model, h',r*w,'gap',2*r+1)


if __name__=='__main__':
    a,t = counts(3)
    b,p = counts(5)
    assert all(5*b*t[x]==3*a*p[x] for x in t)
    print('ordered triple multiplicities',set(t.values()),set(p.values()))
    triangles()
    print('1024 switched K6 cases OK')
    layers(3)
    layers(15)
