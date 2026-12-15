"""Four-cycle encoding in cyclelift.md, Python >=3.10 and NetworkX.
Simple graphs with nonnegative integer labels. Assertions enabled.
"""
from itertools import combinations
from random import Random
import networkx as nx

from starweb import P, edge, entry, invert, slice_projection
from slotpivot import pm
from hinge import star


def encode(G, T, pairs=None):
    """Return new graph, pruned old graph, labels, four-blocks and helpers."""
    T = sorted(T)
    assert T and set(T) <= set(G) and min(G)>=0 and pm(G)
    V = set(G)
    supported = {e for e in combinations(T,2) if pm(G.subgraph(V-set(e)))}
    pairs = sorted(supported) if pairs is None else list(pairs)
    assert pairs and set(pairs) <= supported and len(set(pairs)) == len(pairs)
    active = sorted(set().union(*pairs))
    B = G.copy()
    for v in active:
        keep,_ = star(B,T,v)
        B.remove_edges_from((v,w) for w in set(B[v])-keep)
        assert B.degree[v] < len(T)
    M = nx.max_weight_matching(B,maxcardinality=True)
    assert 2*len(M)==len(B)
    mate = {i:j for a,b in M for i,j in ((a,b),(b,a))}
    L,R,a,b = range(max(G)+1,max(G)+5)
    F = B.copy()
    F.add_edges_from((mate[i],L) for i in T)
    F.add_edges_from([(L,R),(R,a),(R,b),(a,b)])
    pins = list(range(b+1,b+1+4*len(pairs)))
    F.add_edges_from(combinations(pins,2))
    blocks = {}
    for k,(i,j) in enumerate(pairs):
        X = pins[4*k:4*k+4]
        F.remove_edges_from(zip(X,X[1:]+X[:1]))
        F.add_edges_from(zip([i,j,a,b],X))
        blocks[i,j] = X
    return F,B,pins,blocks,(L,R,a,b)


def lift(G,B,pairs,point,live):
    """Pull back any dominant raw restriction of the new inverse.
    Edges in point and live use increasing label order.
    """
    active = set().union(*pairs)
    live = set(live)
    old = {edge(i,j) for i,j in B.edges}
    weights = {edge(*e):point[edge(*e)] if edge(*e) in old else 0 for e in G.edges}
    free = {e for e in old if e in live or active.intersection(e)}
    return weights, sorted(free)


def inverse(V,w):
    return invert([[entry(w,i,j) for j in V] for i in V])


def check(G,T,pairs,rng,local=False):
    F,B,pins,blocks,(L,R,a,b) = encode(G,T,pairs)
    w = {edge(*e):rng.randrange(1,P) for e in F.edges}
    # Test fixtures have consecutive labels.
    H = inverse(range(len(B)),w)
    u = [sum(H[i][j]*entry(w,j,L) for j in B)%P for i in B]
    lam = entry(w,a,b)*entry(w,L,R)**2*pow(entry(w,R,a)*entry(w,R,b),-1,P)%P
    Z = inverse(range(len(F)),w)
    K = invert([[Z[i][j] for j in pins] for i in pins])
    for (i,j),X in blocks.items():
        r,s,t,v = [x-pins[0] for x in X]
        num,den = K[r][s]*K[t][v],K[s][t]*K[r][v]
        assert den%P and num%P
        assert (num*u[i]*u[j]-den*lam*H[i][j])%P==0
    if local:
        E,candidates,keep,_,_ = slice_projection(F,pins)
        assert len(candidates)==len(blocks) and len(E)==len(keep)+len(blocks)
        assert all(len(M)==4 for M in candidates)


if __name__=='__main__':
    rng = Random(11839)
    check(nx.complete_graph(4),range(4),[(0,1),(2,3)],rng,True)
    for n in (4,6,8):
        for _ in range(6):
            G = nx.empty_graph(n)
            G.add_edges_from((i,i+1) for i in range(0,n,2))
            G.add_edges_from(e for e in combinations(G,2) if rng.randrange(2))
            check(G,range(n),None,rng)
    print("19 graph reductions, signed inverse ratios and two local circuits")
