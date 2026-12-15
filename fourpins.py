"""Small exact checker for fourpins.md. Requires SymPy and NetworkX.
Enumerates the subspaces and expands symbolic determinants. For scaling
to large graphs the proof uses polynomial block rank and valuations.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb
from random import Random

import networkx as nx
import sympy as sp

z = sp.Symbol('z')
F = 5
LINES = (1,2,3,4)
VEC = {1:(1,0),2:(0,1),3:(1,1),4:(1,z)}
DIM = [0,1,1,1,1,2]


def join(a,b):
    return b if a==0 or a==b else a if b==0 else F


def meet(a,b):
    return b if a==F or a==b else a if b==F else 0


def below(X,Y):
    return all(meet(x,y)==x for x,y in zip(X,Y))


def sub(a):
    return range(6) if a==F else (0,) if not a else (0,a)


def columns(a,b):
    """Basis lifts from b/a into the plane."""
    if a==b:
        return []
    if not a:
        return [VEC[1],VEC[2]] if b==F else [VEC[b]]
    return [VEC[2] if a==1 else VEC[1]]


def rows(a,b):
    """Output coordinates on b/a."""
    if a==b:
        return []
    if not a:
        if b==F:
            return [VEC[1],VEC[2]]
        return [VEC[2] if b==2 else VEC[1]]
    x,y = VEC[a]
    return [(-y,x)]


def spread(f):
    """Number of noncollision roots with multiplicity over the function field."""
    P = sp.Poly(f,z)
    assert not P.is_zero
    for a in (0,1):
        while P.degree()>0 and P.eval(a)==0:
            P = P.exquo(sp.Poly(z-a,z))
    return P.degree()


class System:
    def __init__(self,n,N):
        self.n = n
        self.N = [tuple(sorted(S)) for S in N]
        self.a = {(i,j):sp.Symbol(f'a{i}_{j}') for i,S in enumerate(N) for j in S}
        self.scalar = lru_cache(None)(self.scalar)
        self.profiles = lru_cache(None)(self.profiles)
        self.factor = lru_cache(None)(self.factor)

    def image(self,X):
        def span(S):
            d = 0
            for v in S:
                d = join(d,X[v])
            return d
        return tuple(span(S) for S in self.N)

    def matrix(self,P,X):
        assert below(P,X)
        C = [(j,x,y) for j,(a,b) in enumerate(zip(P,X)) for x,y in columns(a,b)]
        R = [(i,x,y) for i,(a,b) in enumerate(zip(self.image(P),self.image(X)))
             for x,y in rows(a,b)]
        return sp.Matrix(len(R),len(C),lambda k,l:
                         self.a.get((R[k][0],C[l][0]),0)*
                         (R[k][1]*C[l][1]+R[k][2]*C[l][2]))

    def factor(self,P,X):
        Q = self.matrix(P,X)
        assert Q.rows == Q.cols
        return sp.expand(Q.det(method='domain-ge'))

    def profiles(self,domain):
        best,opts = -1,[]
        for X in product(*(sub(v) for v in domain)):
            d = sum(DIM[v] for v in X)-sum(DIM[v] for v in self.image(X))
            if d>best:
                best,opts = d,[X]
            elif d==best:
                opts.append(X)
        M = min(opts,key=lambda X:sum(DIM[v] for v in X))
        assert M in opts
        active = {}
        for X in opts:
            if X==M:
                continue
            smaller = [P for P in opts if P!=X and below(P,X)]
            P = max(smaller,key=lambda P:sum(DIM[v] for v in P))
            if all(below(U,P) for U in smaller):
                f = self.factor(P,X)
                if spread(f):
                    active[X] = f
        return best,M,active

    def scalar(self,T):
        G = nx.Graph()
        G.add_edges_from(((0,i),(1,j)) for i,N in enumerate(self.N) for j in N if j in T)
        return len(T)-len(nx.max_weight_matching(G,maxcardinality=True))

    def separates(self,X,u,v):
        if u==v or not X[u] or not X[v] or X[u]==X[v]!=F:
            return False
        T = frozenset(i for i,x in enumerate(X) if x)
        return self.scalar(T)-self.scalar(T-{u,v})==2

    def accept(self,old,u,v):
        @lru_cache(None)
        def visit(D):
            delta,M,active = self.profiles(D)
            witnesses = [X for X in (M,*active) if self.separates(X,u,v)]
            if not witnesses:
                return False
            if any(not any(self.separates(X,a,b) for a,b in old) for X in witnesses):
                return True
            # A single ordinary pivot suffices if one is available.
            pivot = next(((a,b) for a,b in old if self.separates(M,a,b)),None)
            for a,b in ([pivot] if pivot else old):
                for left,right in [(0,F),(F,0)]+[(c,c) for c in LINES]:
                    Q = list(D)
                    Q[a],Q[b] = meet(Q[a],left),meet(Q[b],right)
                    Q = tuple(Q)
                    if self.profiles(Q)[0] < delta and visit(Q):
                        return True
            return False
        return visit((F,)*self.n)

    def retain(self,L):
        kept = []
        for u,v in L:
            if self.accept(kept,u,v):
                kept.append((u,v))
        assert len(kept) <= comb(self.scalar(frozenset(range(self.n))),2)
        return kept


def example():
    # Each private row sees a pair and both context columns. Two more
    # rows force a nonconstant cross-ratio on the first endpoints.
    A = System(10,[{i,4+i,8,9} for i in range(4)]+[set(range(4))]*2)
    D = (1,2,3,4,1,2,3,4,F,F)
    delta,M,active = A.profiles(D)
    assert delta==0 and M==(0,)*10 and len(active)==2
    X = D[:8]+(0,0)
    Y = (0,)*4+D[4:]
    assert set(active)=={X,Y} and not A.separates(Y,0,1)
    f = active[X]
    assert spread(f)==1
    assert all(A.separates(X,i,j) for i,j in combinations(range(4),2))
    assert not any(A.separates(X,i,i+4) for i in range(4))
    # Check the moving root directly without using the cap criterion.
    B = A.matrix((0,)*10,D)
    value = {a:q for a,q in zip(A.a.values(),sp.primerange(2,200))}
    B = B.subs(value)
    root, = sp.solve(f.subs(value),z)
    assert root not in (0,1)
    w, = B.subs(z,root).nullspace()
    assert all(w[i]!=0 for i in range(8)) and all(w[i]==0 for i in range(8,12))
    print('moving cross-ratio',root)


def test():
    example()
    # A free ordinary kernel below a moving factor, with a dependent
    # column which the moving block can activate through a shared row.
    N = [set(range(4)),set(range(4)),{0,4}]
    A = System(6,N)
    D = (1,2,3,4,F,F)
    delta,M,active = A.profiles(D)
    assert delta==2 and M==(0,0,0,0,0,F)
    X, = active
    assert X==(1,2,3,4,1,F) and A.separates(X,4,1)
    assert not A.separates(X,0,4)
    A = System(8,[{1,2,3},{0,1,3},{0,1,4,6,7},{0,1,2,3,4,5}])
    D = (1,2,3,4,1,F,F,F)
    delta,M,active = A.profiles(D)
    assert delta==3 and M==(0,0,0,0,1,1,F,F)
    assert set(active)=={D}
    # Two disjoint moving blocks give two modes, never their union.
    A = System(8,[set(range(4))]*2+[set(range(4,8))]*2)
    delta,M,active = A.profiles((1,2,3,4)*2)
    assert delta==0 and len(active)==2
    assert not any(A.separates(X,0,4) for X in active)
    # Multiple noncollision roots belonging to a single quotient.
    A = System(8,[set(range(8))]*4)
    D = (1,1,2,2,3,3,4,4)
    I = sp.eye(2)
    O = sp.zeros(2)
    J = sp.Matrix([[0,2],[1,0]])
    Z = sp.Matrix.vstack(sp.Matrix.hstack(I,O,I,I),sp.Matrix.hstack(O,I,I,J))
    Q = A.matrix((0,)*8,D).subs({a:Z[i,j] for (i,j),a in A.a.items()})
    assert Q.det() in (z**2-2,2-z**2)
    # Independent brute matching for all contexts of small presentations.
    rng = Random(137)
    count = 0
    for _ in range(12):
        N = [{0},{1}]
        for i in range(2):
            N[i].update(j for j in range(2,6) if rng.randrange(2))
        A = System(6,N)
        L = rng.sample(list(combinations(range(6),2)),7)
        out = A.retain(L)
        for W in combinations(range(6),2):
            def possible(E):
                for u,v in E:
                    for x,y in product(N[0],N[1]):
                        if len({u,v,x,y,*W})==6:
                            return True
                return False
            assert possible(L)==possible(out)
            count += 1
    print('contexts',count)


if __name__=='__main__':
    test()
