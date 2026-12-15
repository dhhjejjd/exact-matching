"""Triangle basis for inverse skew circulations, see trihom.md.
Python 3.10+, NetworkX and SymPy. Assumes a simple factor-critical graph.
"""
from itertools import combinations
from random import Random

import networkx as nx
import sympy as sp


def perfect(G):
    return 2*len(nx.max_weight_matching(G, maxcardinality=True)) == len(G)


def triangle_basis(G, order=None):
    """Return (vertex -> row index, list of independent skew matrices).
    The first vertex is pinned. Every prefix of order must be connected.
    """
    if order is None:
        p = min(G)
        order = list(nx.bfs_tree(G,p))
    if len(order) != len(G) or set(order) != set(G):
        raise ValueError('need a permutation of the vertices')
    n = len(order)
    index = {v:j for j,v in enumerate(order)}
    vertices = set(G)
    forms = []
    for j in range(1,n):
        x = order[j]
        if not any(index[v]<j for v in G[x]):
            raise ValueError('disconnected prefix')
        link = nx.Graph()
        link.add_nodes_from(range(j))
        for a,b in combinations(range(j),2):
            if not perfect(G.subgraph(vertices-{x,order[a],order[b]})):
                link.add_edge(a,b)
        # Lift old solutions using zero constants at the forest roots.
        for group in nx.connected_components(link):
            root = min(group)
            for a,b in nx.bfs_edges(link,root):
                for H in forms:
                    H[j,b] = H[j,a]+H[a,b]
                    H[b,j] = -H[j,b]
        # One more free value for each component not containing the pin.
        for group in nx.connected_components(link):
            if 0 not in group:
                H = sp.zeros(n)
                for a in group:
                    H[j,a],H[a,j] = 1,-1
                forms.append(H)
    return index,forms


def check_graph(G,order=None):
    """Compare with an exact polynomial expansion in a cycle basis."""
    from flowblade import circulation_forms
    index,L = triangle_basis(G,order)
    V = sorted(G,key=index.get)
    p = V[0]
    pairs = list(combinations(V[1:],2))
    chosen = [[M[index[v],index[w]] for v,w in pairs] for M in L]
    # Independent implementation of the numerator span, with a pin
    # local to each circulation block. Recenter all forms at p.
    rows = []
    for lookup,M in circulation_forms(G):
        def h(i,j):
            return M[lookup[i],lookup[j]]
        rows.append([h(v,w)-h(v,p)-h(p,w) for v,w in pairs])
    def rank(A):
        return sp.polys.matrices.DomainMatrix.from_Matrix(sp.Matrix(A)).rank() if A else 0
    assert rank(chosen)==len(chosen)==rank(rows)==rank(chosen+rows)
    # Verify all equations, including those omitted from the forests.
    for x,y,z in combinations(V,3):
        if not perfect(G.subgraph(set(G)-{x,y,z})):
            a,b,c = index[x],index[y],index[z]
            assert all(M[a,b]+M[b,c]+M[c,a]==0 for M in L)
    return len(chosen)


def check():
    atlas = 0
    for G in nx.graph_atlas_g():
        if len(G)<3 or len(G)%2==0:
            continue
        if all(perfect(G.subgraph(set(G)-{v})) for v in G):
            check_graph(G)
            atlas += 1
    assert atlas==431
    rng = Random(2684)
    for _ in range(24):
        n = rng.choice([9,11])
        G = nx.cycle_graph(n)
        G.add_edges_from(rng.sample(list(nx.non_edges(G)),rng.randrange(6)))
        order = list(nx.dfs_preorder_nodes(G,rng.randrange(n)))
        check_graph(G,order)
    # On two triangles sharing a pin, all four outer triples work.
    # Using only those four vertices to build equations gives a false rank.
    G = nx.Graph()
    nx.add_cycle(G,[0,1,2])
    nx.add_cycle(G,[0,3,4])
    assert check_graph(G)==2
    assert all(perfect(G.subgraph(set(G)-set(X))) for X in combinations([1,2,3,4],3))
    assert len(triangle_basis(nx.complete_graph(9))[1])==28
    assert len(triangle_basis(nx.cycle_graph(11))[1])==1
    print('Exact spans agree:',atlas,'atlas graphs and 24 larger graphs')


if __name__ == '__main__':
    check()

