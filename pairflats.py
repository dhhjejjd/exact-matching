"""Pair representatives by alternating forms. Ordered integer vertices.
Python >=3.10, NetworkX. SymPy for the independent checks only.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb

import networkx as nx


def sign(xs):
    return (-1)**sum(y<x for i,x in enumerate(xs) for y in xs[i+1:])


class Oracle:
    def __init__(self,H):
        self.H = H
        self.V = frozenset(H)
        self.order = sorted(H)
        self.matchsize = lru_cache(None)(self.matchsize)
        self.factors = lru_cache(None)(self.factors)
        self.projection = lru_cache(None)(self.projection)
        self.nu = self.matchsize(frozenset())
        self.r = len(H)-2*self.nu

    def matchsize(self,X):
        return len(nx.max_weight_matching(self.H.subgraph(self.V-X),maxcardinality=True))

    def independent(self,X):
        return len(X)<=self.r and self.matchsize(X)==self.nu

    def add(self,I,x):
        J = I | {x}
        return J if self.independent(J) else I

    def inside(self,I,x):
        return x in I or not self.independent(I | {x})

    def factors(self,B):
        """Sorted basis complement, sign and canonical allowed components."""
        G = nx.Graph()
        G.add_nodes_from(self.V-B)
        for u,v in self.H.subgraph(self.V-B).edges:
            if self.matchsize(B | {u,v}) == self.nu-1:
                G.add_edge(u,v)
        comp = tuple(sorted(tuple(sorted(S)) for S in nx.connected_components(G)))
        assert all(len(S)%2==0 for S in comp)
        return sign([v for S in comp for v in S]),comp

    def minor(self,C,x):
        B = C | {x}
        assert x not in C and len(B)==self.r and self.independent(B)
        s,components = self.factors(B)
        return (s*sign(sorted(C)+[x]+sorted(self.V-B)),components)

    def projection(self,I,x,y):
        """Return rank 0/2 or ratio of y to x on a rank-one projection."""
        if self.inside(I,x):
            return 0 if self.inside(I,y) else 'inf'
        if not self.inside(I | {x},y):
            return 2
        if self.inside(I,y):
            return 'zero'
        B = I | {x}
        for v in self.order:
            B = self.add(B,v)
        C = B-{x}
        sx,cx = self.minor(C,x)
        sy,cy = self.minor(C,y)
        powers = Counter(cy)
        powers.subtract(cx)
        return (sx*sy,tuple(sorted((a,b) for a,b in powers.items() if b)))

    def separates(self,I,J,x,y):
        a,b = self.projection(I,x,y),self.projection(J,x,y)
        return a!=0 and b!=0 and (a==2 or b==2 or a!=b)

    def blocked(self,I,J,u,v):
        a,b = self.inside(I,u),self.inside(I,v)
        c,d = self.inside(J,u),self.inside(J,v)
        return (a and b) or (c and d) or (a and c) or (b and d)

    def accept(self,old,x,y,h):
        @lru_cache(None)
        def search(state):
            if any(not self.separates(I,J,x,y) for I,J in state):
                return False
            for u,v in old:
                if any(self.blocked(I,J,u,v) for I,J in state):
                    continue
                for j,(I,J) in enumerate(state):
                    for P,Q in [(self.add(self.add(I,u),v),J),
                                (I,self.add(self.add(J,u),v)),
                                (self.add(I,u),self.add(J,u)),
                                (self.add(I,v),self.add(J,v))]:
                        if search(state[:j]+((P,Q),)+state[j+1:]):
                            return True
                return False
            return True
        return search(((frozenset(),frozenset()),)*h)

    def retain(self,edges,t=2):
        """Input order is respected. The caller supplies the class bound."""
        assert t>=1
        h=(t+1)//2
        kept = []
        for u,v in edges:
            if self.accept(kept,u,v,h):
                kept.append((u,v))
        assert len(kept)<=comb(self.r*(self.r-1)//2+h-1,h)
        return tuple(kept)
