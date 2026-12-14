"""Finite checks for triangle replacement. Python 3.10+, NetworkX."""
from collections import Counter
from itertools import combinations
from math import comb
from random import Random
import networkx as nx


def expand(H,S):
    G = nx.Graph()
    def end(u,v):
        return (u,v) if u in S else (u,None)
    for u,v in H.edges:
        G.add_edge(end(u,v),end(v,u),external=True)
    for u in S:
        G.add_edges_from(combinations([end(u,v) for v in H[u]],2),external=False)
    return G


def matchings(G):
    # Enumerate actual perfect matchings by branching at an uncovered vertex.
    nbr = {u:set(G[u]) for u in G}
    def rec(V,k):
        if not V:
            yield k
            return
        u = min(V,key=lambda x:len(nbr[x]&V))
        for v in nbr[u]&V:
            yield from rec(V-{u,v},k+int(G[u][v]['external']))
    return Counter(rec(set(G),0))


def even(H):
    generators = [set(frozenset((x,y)) for x,y in zip(C,C[1:]+C[:1]))
                  for C in nx.cycle_basis(H)]
    family = [set()]
    for Z in generators:
        family += [W^Z for W in family]
    return family


def distribution(H):
    result = Counter()
    for X in even(H):
        n,w = len(H),len(X)
        for a in range(w+1):
            for b in range(n-w+1):
                result[2*w+a+3*b] += comb(w,a)*comb(n-w,b)
    return result


def extreme(H,S,high):
    # Enforce two visited expanded vertices by keeping just one external
    # edge at each of the two triangles in the matching graph.
    F = expand(H,set(H))
    vals = []
    for u,v in combinations(S,2):
        for a in H[u]:
            for b in H[v]:
                G = F.copy()
                for x,y in ((u,a),(v,b)):
                    for z in H[x]:
                        if y!=z:
                            G.remove_edges_from([((x,z),(z,x))])
                for i,j in G.edges:
                    x = i[0]
                    cost = int(x not in S) if high else 1+int(x in S)
                    G[i][j]['weight'] = (1 if high else -1)*cost*int(i[0]==j[0])
                M = nx.max_weight_matching(G,maxcardinality=True)
                if 2*len(M)==len(G):
                    vals.append(sum(abs(G[i][j]['weight']) for i,j in M))
    return (max if high else min)(vals) if vals else None


def partial(H,S):
    T = H.subgraph(set(H)-S)
    assert len(S)>=len(T) and all(T.degree(x)<=2 for x in T)
    circles = [set(C) for C in nx.cycle_basis(T)]
    def sums(used):
        Z = {0}
        for C in circles:
            if not C&used:
                Z |= {x+len(C) for x in Z}
        return Z
    R = {y+3*b for y in sums(set()) for b in range(len(S)+1)}
    for u in S:
        for a,c in combinations(set(H[u])-S,2):
            for P in nx.all_simple_paths(T,a,c):
                R |= {2+len(P)+y+i+3*b for y in sums(set(P))
                      for i in (0,1) for b in range(len(S))}
    lo = extreme(H,S,False)
    if lo is not None:
        R.update(range(lo,3*len(S)+extreme(H,S,True)+1))
    return R


def dim(G,edges):
    K = nx.Graph()
    K.add_nodes_from(G)
    K.add_edges_from(edges)
    return len(edges)-len(G)+nx.number_connected_components(K)


def cuts(H,G):
    E = set(H.edges)
    L = set(G.edges)
    rng = Random(23)
    checked = 0
    for t in range((len(E)+2)//3,len(E)//2+1):
        for C in combinations(E,t):
            A = set(C)
            b = len(set().union(*A)&set().union(*(E-A)))
            r = dim(H,E)-dim(H,A)-dim(H,E-A)
            assert 6*(r-1)>=b
            X = {(u,v) for u,v in L if ((u[0],v[0]) in A or (v[0],u[0]) in A)
                 or (u[0]==v[0] and rng.randrange(2))}
            assert dim(G,L)-dim(G,X)-dim(G,L-X)>=r
            checked += 1
    return checked


if __name__=='__main__':
    rng = Random(73)
    for H in (nx.complete_graph(4),nx.complete_bipartite_graph(3,3),
              nx.cubical_graph(),nx.petersen_graph()):
        n = len(H)
        G = expand(H,set(H))
        M = G.size()
        D = distribution(H)
        assert sum(D.values())==2**(M-len(G)+1)
        g = min(len(C) for C in even(H) if C)
        assert set(D)==set(range(0,3*n+1,3))|set(range(2*g,3*n+1))
        if n<=8:
            assert D==Counter(M-k for k in matchings(expand(G,set(G))).elements())
        print(n,'center',D[M//2],'balanced tests',cuts(H,G) if n<=8 else 'skipped')
        for _ in range(3):
            while True:
                S = set(rng.sample(list(H),n//2))
                T = H.subgraph(set(H)-S)
                if max(dict(T.degree()).values())<=2:
                    break
            J = expand(H,S)
            assert partial(H,S)=={J.size()-k for k in matchings(expand(J,set(J)))}
    print('12 partial spectra passed')

