"""Finite checks for cubicband.md, Python 3.10+, NetworkX 3.x.
Cycle space enumeration here is only for small graphs.
"""
from collections import defaultdict
from itertools import combinations
import networkx as nx


def basis(G):
    # BFS spanning forest.
    out = []
    for S in nx.connected_components(G):
        T = nx.bfs_tree(G,next(iter(S))).to_undirected()
        for u,v in G.subgraph(S).edges:
            if not T.has_edge(u,v):
                P = nx.shortest_path(T,u,v)
                out.append({frozenset((x,y)) for x,y in zip(P,P[1:]+P[:1])})
    return out


def words(B):
    W = [set()]
    for C in B:
        W += [X^C for X in W]
    return W


def gadget(G,B):
    columns = defaultdict(list)
    for e in G.edges:
        f = frozenset(e)
        columns[tuple(i for i,A in enumerate(B) if f in A)].append(f)
    for I,E in columns.items():
        if not I or len(E)!=1:
            continue
        e = E[0]
        C = B[I[0]]
        F = set(C)
        for f in C-{e}:
            F.update(next(A for A in B if (e in A)!=(f in A)))
        H = nx.Graph()
        H.add_edges_from(map(tuple,F-{e}))
        u,v = e
        P,Q = list(nx.edge_disjoint_paths(H,u,v))[:2]
        A,D = [{frozenset(x) for x in zip(p,p[1:])}|{e} for p in (P,Q)]
        assert A&D=={e} and len(A^D)==len(A)+len(D)-2
        assert len(A|D)<=max(map(len,B))**2
        return A,D


def check_graph(G):
    n = len(G)
    deficit = 3*n-2*G.size()
    B = basis(G)
    W = words(B)
    assert 6*max(map(len,W))>=5*(n-deficit)
    if 5*deficit<n:
        assert gadget(G,B)
    return int(5*deficit<n)


def tree_caps(b):
    # Start with a three-leaf star and repeatedly branch at a leaf.
    G = nx.star_graph(3)
    for _ in range(b-3):
        u = next(x for x in G if G.degree(x)==1)
        G.add_edges_from([(u,len(G)),(u,len(G)+1)])
    for u in [x for x in G if G.degree(x)==1]:
        a = len(G)
        G.add_edges_from(combinations(range(a,a+4),2))
        G.remove_edge(a,a+1)
        G.add_edges_from([(u,a),(u,a+1)])
    return G


def interpolate():
    # Two K4 copies supply a difference of two per pair.
    G = nx.disjoint_union_all([nx.complete_graph(4) for _ in range(12)])
    copies = []
    for S in nx.connected_components(G):
        H = G.subgraph(S)
        copies.append(gadget(H,basis(H)))
    choices = []
    for i in range(0,len(copies),2):
        A,B = copies[i]
        C,D = copies[i+1]
        assert (len(A),len(B))==(len(C),len(D))
        choices.append((A^B,A|D))
    reserve = {}
    for j in range(len(choices)+1):
        X = set().union(*(pair[int(i<j)] for i,pair in enumerate(choices)))
        reserve[len(X)] = X
    low,high = min(reserve),max(reserve)
    H = nx.convert_node_labels_to_integers(nx.cubical_graph(),first_label=len(G))
    B = basis(H)
    T = max(words(B),key=len)
    path = [set()]
    # Recover the unique set of fundamental cycles via the private chords.
    for C in B:
        e = next(e for e in C if sum(e in D for D in B)==1)
        if e in T:
            path.append(path[-1]^C)
    assert path[-1]==T
    for k in range(low,len(T)+high+1,2):
        X = next(X for X in path if k-len(X) in reserve)
        W = X|reserve[k-len(X)]
        F = nx.Graph()
        F.add_edges_from(map(tuple,W))
        assert F.size()==k and all(d==2 for _,d in F.degree())
    print('constructed even targets',low,len(T)+high)


if __name__=='__main__':
    graphs = [G for G in nx.graph_atlas_g() if max(dict(G.degree()).values(),default=0)<=3]
    print('atlas, dense cases',len(graphs),sum(check_graph(G) for G in graphs))
    for b in range(3,7):
        G = tree_caps(b)
        assert len(G)==6*b-2 and all(d==3 for _,d in G.degree())
        H = G.copy()
        H.remove_edges_from(list(nx.bridges(G)))
        assert sum(max(map(len,words(basis(H.subgraph(S)))))
                   for S in nx.connected_components(H))==5*b
    interpolate()

