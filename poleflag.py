"""Pole rank and slice construction for poleflag.md.
Python >=3.10, assertions, NetworkX. Simple integer-labelled graphs.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import networkx as nx

from starweb import P, independent, edge, witness, entry, raw_columns, invert
from slotpivot import pm


def pf(S,w):
    V = sorted(S)
    A = [[entry(w,i,j) for j in V] for i in V]
    ans = 1
    for i in range(0,len(V),2):
        k = next((j for j in range(i+1,len(V)) if A[i][j]),None)
        if k is None:
            return 0
        if k!=i+1:
            A[k],A[i+1] = A[i+1],A[k]
            for row in A:
                row[k],row[i+1] = row[i+1],row[k]
            ans = -ans
        ans = ans*A[i][i+1]%P
        z = pow(A[i][i+1],-1,P)
        for a,b in combinations(range(i+2,len(V)),2):
            val = A[a][b]+z*(A[i][b]*A[i+1][a]-A[i][a]*A[i+1][b])
            A[a][b],A[b][a] = val%P, -val%P
    return ans


def slope(S,e,w):
    i,j = e
    return (-1)**sum(i<v<j for v in S)*pf(S-set(e),w)%P


def merge(tests):
    """Each condition comes with a separate point and individual degree."""
    pts = [w.copy() for w,_,_ in tests]
    bound = sum(d for w,test,d in tests)
    assert bound<P
    for e in pts[0]:
        vals = {w[e] for w in pts}
        if len(vals)==1:
            continue
        for x in range(bound+1):
            for w in pts:
                w[e] = x
            if all(test(w) for w,(_,test,_) in zip(pts,tests)):
                break
        else:
            raise AssertionError("merge")
    assert all(test(pts[0]) for _,test,_ in tests)
    return pts[0]


def dual(B,v):
    """Return a functional zero on rows of B and one at v."""
    A = [list(r)+[0] for r in B]+[list(v)+[1]]
    cols = []
    for j in range(len(v)):
        i = len(cols)
        k = next((k for k in range(i,len(A)) if A[k][j]%P),None)
        if k is None:
            continue
        cols.append(j)
        z = pow(A[k][j],-1,P)
        A[k],A[i] = A[i],[x*z%P for x in A[k]]
        for b in range(len(A)):
            if b!=i:
                A[b] = [(x-A[b][j]*y)%P for x,y in zip(A[b],A[i])]
    assert len(cols)==len(A)
    out = [0]*len(v)
    for j,row in zip(cols,A):
        out[j] = row[-1]
    return out


def qrank(rows):
    pivots = {}
    for row in rows:
        a = list(map(Fraction,row))
        for j,x in enumerate(a):
            if not x:
                continue
            if j not in pivots:
                pivots[j] = [y/x for y in a]
                break
            a[:] = [y-x*z for y,z in zip(a,pivots[j])]
    return len(pivots)


class Poles:
    def __init__(self,G):
        self.G = G
        self.edges = sorted(edge(*e) for e in G.edges)
        self.used = {}
        self.sep = 0

    @lru_cache(None)
    def factors(self,S):
        assert pm(self.G.subgraph(S))
        H = nx.Graph()
        H.add_nodes_from(S)
        H.add_edges_from((i,j) for i,j in self.G.subgraph(S).edges
                         if pm(self.G.subgraph(S-{i,j})))
        out = []
        for group in nx.connected_components(H):
            f = frozenset(group)
            self.used[f] = {edge(*e) for e in H.subgraph(f).edges}
            out.append(f)
        return out

    def point(self,I,J):
        W = witness(self.G,I,J)
        assert W is not None
        return {e:int(e in W) for e in self.edges}

    def require(self,S):
        return self.point(S,S),lambda w:pf(S,w),1

    def separate(self,f,g,e):
        """Witness (3) using a mixed minor (4)."""
        self.sep += 1
        if not self.used[f]-self.used[g]:
            f,g = g,f
        a = min(self.used[f]-self.used[g])
        I,J = f-set(e),f-set(a)
        def minor(w):
            return len(independent([[entry(w,u,v) for v in J] for u in I]))==len(I)
        w = merge([(self.point(I,J),minor,2),self.require(I),self.require(g-set(e))])
        def test(w):
            return (slope(f,e,w)*pf(g,w)-slope(g,e,w)*pf(f,w))%P
        for x in range(4):
            w[a] = x
            if test(w) and slope(f,e,w):
                return w,test,2
        raise AssertionError('root separation')

    def log_test(self,e,coeff):
        f = next(iter(coeff))
        tests = [self.require(g-set(e)) for g in coeff]
        tests += [self.separate(f,g,e) for g in coeff if g!=f]
        w = merge(tests)
        def numerator(w):
            num,den = 0,1
            for g,c in coeff.items():
                value = pf(g,w)
                num = (num*value+den*c*slope(g,e,w))%P
                den = den*value%P
            return num
        for x in range(2*len(coeff)+1):
            w[e] = x
            if numerator(w) and all(pf(g,w) for g in coeff):
                return w,numerator,len(coeff)
        raise AssertionError('pole')

    def solve(self,ratios,pivots):
        """ratios: lists of (vertex set, exponent) pairs. Ignore signs.
        Returns attained rank, upper bound, raw point, independent edges.
        Only equal ranks certify a dominant slice.
        """
        inputs = set(map(frozenset,pivots))
        cols = []
        for expression in ratios:
            col = Counter()
            for S,k in expression:
                S = frozenset(S)
                inputs.add(S)
                for f in self.factors(S):
                    col[f] += k
            cols.append(col)
        A = {f:[c[f] for c in cols] for f in self.used}
        A = {f:a for f,a in A.items() if any(a)}
        d = qrank(A.values())
        assert d==len(independent(A.values()))
        assert 10*(len(inputs)+1)*(d+1)<P
        seed = [[sum(a[j] for f,a in A.items() if v in f)
                 for j in range(len(cols))] for v in self.G]
        S = [seed[i] for i in independent(seed)]
        tests = [self.require(F) for F in inputs]
        assert tests
        while len(S)<d:
            best = None
            for e in self.edges:
                group = [f for f in A if e in self.used[f]]
                V = S+[A[f] for f in group]
                extra = independent(V)[len(S):]
                if extra and (best is None or len(extra)<best[0]):
                    best = len(extra),e,group,V[extra[0]]
                    if len(extra)==1:
                        break
            gap,e,group,v = best
            h = dual(S,v)
            c = {f:sum(x*y for x,y in zip(A[f],h))%P for f in group}
            tests.append(self.log_test(e,{f:v for f,v in c.items() if v}))
            if gap>1:
                break
            S.append(v)
        w = merge(tests)
        base = {f:pow(pf(f,w),-1,P) for f in A}
        jac = []
        for e in self.edges:
            vals = [0]*len(cols)
            for f,a in A.items():
                if e in self.used[f]:
                    z = slope(f,e,w)*base[f]%P
                    vals = [(x+z*y)%P for x,y in zip(vals,a)]
            jac.append(vals)
        live = [self.edges[i] for i in independent(jac)]
        assert len(S)+(len(S)<d)<=len(live)<=d
        return len(live),d,w,live


def solve_entries(G,T,schur=False,pairs=None):
    V = frozenset(G)
    U = V-set(T) if schur else V
    assert pm(G) and pm(G.subgraph(U))
    selected,expressions = [],[]
    for e in combinations(sorted(T),2) if pairs is None else pairs:
        W = U ^ set(e)
        if pm(G.subgraph(W)):
            selected.append(e)
            expressions.append([(W,1),(U,-1)])
    ctx = Poles(G)
    got,upper,w,live = ctx.solve(expressions,[U,V])
    return selected,got,upper,w,live,ctx.sep


def tests():
    from starweb import blocks
    from longrelation import triangles, doubling, sample
    from random import Random
    rng = Random(3251)
    def check(G,T,schur,pairs=None):
        E,d,upper,w,live,sep = solve_entries(G,T,schur,pairs)
        if schur:
            rows = raw_columns(G,T,E,w,True)
        else:
            R = invert([[entry(w,i,j) for j in G] for i in G])
            rows = {(a,b):[(R[a][i]*R[b][j]-R[a][j]*R[b][i])%P for i,j in E]
                    for a,b in live}
        assert len(independent([rows[e] for e in live]))==d
        print('variables, rank, bound, pole separations',len(E),d,upper,sep)
        return d,upper,sep

    cycle = [(2,3),(3,4),(4,5),(2,5)]
    d,upper,sep = check(nx.complete_graph(6),range(2,6),False,cycle)
    assert d==upper==4 and sep
    for fixed in [False,True]:
        G,T = blocks(4,1,fixed)
        d,upper,_ = check(G,T,True)
        assert d==upper==6-int(fixed)
    G = nx.Graph([(4,5)])
    G.add_edges_from((i,j) for i in range(4) for j in [4,5])
    # The full wedge satisfies one non-binomial equation.
    G.add_edges_from([(0,6),(1,7)])
    d,upper,_ = check(G,[0,1,2,3,6,7],True,list(combinations(range(4),2)))
    assert (d,upper)==(5,6)
    for family in [triangles(5),doubling(1)]:
        C,_ = sample(*family,rng)
        G = nx.Graph()
        G.add_nodes_from(range(len(C)))
        G.add_edges_from((i,j) for i,j in combinations(G,2) if C[i][j])
        t = len(family[0])
        d,upper,_ = check(G,range(t),False)
        assert d==upper==t*(t-1)//2-1


if __name__=='__main__':
    tests()
