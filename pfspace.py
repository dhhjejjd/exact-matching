"""Coefficient span of lists of products of induced Pfaffians. See flowblade.md.
A vertex set is represented by an integer bit mask. Each product is an
ordered tuple of masks. Simple edges are oriented by increasing vertex name.
"""
from fractions import Fraction
from random import Random

import networkx as nx


def mask(V):
    return sum(1 << v for v in set(V))


def parity(A,B):
    """Inversions from placing A before B."""
    n = 0
    while A:
        a = A & -A
        n += (B & (a-1)).bit_count()
        A -= a
    return n % 2


def basis(vectors):
    rows = {}
    for v in vectors:
        w = {k:Fraction(c) for k,c in v.items() if c}
        while w:
            k = min(w)
            t = w[k]
            if k not in rows:
                rows[k] = {j:c/t for j,c in w.items()}
                yield v
                break
            for j,c in rows[k].items():
                w[j] = w.get(j,0)-t*c
                if not w[j]:
                    del w[j]


def merge(a,b):
    z = {}
    for (j,U),x in a.items():
        for (k,V),y in b.items():
            if j!=k or any(u&v for u,v in zip(U,V)):
                continue
            key = (j,tuple(u|v for u,v in zip(U,V)))
            sign = (-1)**sum(parity(u,v) for u,v in zip(U,V))
            z[key] = z.get(key,0)+sign*x*y
    return z


def span(G,products,tree=None):
    """Return a basis of the joint coefficient space as sparse index maps.
    tree, if supplied, is a valid tree decomposition with bags as nodes.
    """
    if not len(G):
        return [{j:1 for j in range(len(products))}] if products else []
    if tree is None:
        _,tree = nx.approximation.treewidth_min_fill_in(G)
    root = next(iter(tree))
    bags = list(nx.bfs_tree(tree,root))
    parent = dict(nx.bfs_predecessors(tree,root))
    assigned = {W:[] for W in bags}
    for x,y in G.edges:
        W = next(W for W in bags if x in W and y in W)
        assigned[W].append((1<<x)|(1<<y))
    space = {}
    for W in reversed(bags):
        L = [{(j,(0,)*len(P)):1 for j,P in enumerate(products)}]
        for e in assigned[W]:
            groups = {}
            for j,P in enumerate(products):
                for t in range(1<<len(P)):
                    if all((U & e)==e for h,U in enumerate(P) if t>>h&1):
                        X = tuple(e if t>>h&1 else 0 for h in range(len(P)))
                        groups.setdefault(t.bit_count(),{})[j,X] = 1
            L = list(basis(merge(a,b) for a in L for b in groups.values()))
        for V in tree[W]:
            if V!=parent.get(W):
                child = space.pop(V)
                L = list(basis(merge(a,b) for a in L for b in child))
        gone = mask(W-set(parent.get(W,())))
        def prune(row):
            return {(j,X):v for (j,X),v in row.items()
                    if all((u & gone)==(t & gone) for u,t in zip(X,products[j]))}
        space[W] = list(basis(prune(a) for a in L))
    return [{j:c for (j,_),c in a.items() if c} for a in space[root]]


def test():
    from functools import lru_cache
    import sympy as sp

    rng = Random(481)
    for _ in range(22):
        G = nx.gnp_random_graph(6,.53,seed=rng)
        names = {e:sp.Symbol('z%d%d'%e) for e in G.edges}
        @lru_cache(None)
        def pf(A):
            if A==0:
                return 1
            v = (A & -A).bit_length()-1
            return sum((-1)**((A & ((1<<w)-1)).bit_count()-1)*names[v,w]*
                       pf(A-(1<<v)-(1<<w)) for w in G[v] if w>v and A>>w&1)
        P = [tuple(mask(rng.sample(range(6),rng.choice([0,2,4,6])))
                   for _ in range(2)) for _ in range(8)]
        # The same physical variables occur in every copy.
        P += [(63,0),(0,63),(63,63),(3,12),(5,10),(9,6),(15,0)]
        ans = span(G,P)
        rows = [[a.get(j,0) for j in range(len(P))] for a in ans]
        mon = {}
        for j,(A,B) in enumerate(P):
            for exp,c in sp.Poly(pf(A)*pf(B),*names.values()).terms():
                mon.setdefault(exp,[0]*len(P))[j] = c
        true = list(mon.values())
        assert len(rows)==sp.Matrix(true).rank()==sp.Matrix(rows+true).rank()
    print('Passed 22 signed coefficient-space comparisons')


if __name__=='__main__':
    test()

