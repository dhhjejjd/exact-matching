"""rootsafe.md. Deterministic monomial specialization.
Requires Python >=3.10, NetworkX and local poleflag/starweb/slotpivot.
Input edges and weights use increasing integer vertex labels.
"""
from functools import lru_cache
from itertools import combinations
import networkx as nx
from poleflag import pf, P, edge, merge
from starweb import invert
from slotpivot import pm


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def coprime(a,b):
    a,b = trim(a[:]),trim(b[:])
    while b:
        while len(a)>=len(b):
            x = a[-1]*pow(b[-1],-1,P)%P
            start = len(a)-len(b)
            for i,y in enumerate(b):
                a[start+i] = (a[start+i]-x*y)%P
            trim(a)
        a,b = b,a
    return len(a)==1


@lru_cache(None)
def transform(d):
    return invert([[pow(i,j,P) for j in range(d+1)] for i in range(1,d+2)])


class Lines:
    def __init__(self,edges,cost):
        self.E = frozenset(edge(*e) for e in edges)
        self.cost = cost
        self.calls = 0

    @lru_cache(None)
    def factors(self,V,E):
        G = nx.Graph()
        G.add_nodes_from(V)
        G.add_edges_from(E)
        if not pm(G):
            return None
        A = nx.Graph()
        A.add_nodes_from(V)
        A.add_edges_from((u,v) for u,v in E if u in V and v in V and
                         pm(G.subgraph(V-{u,v})))
        return [frozenset(edge(*e) for e in A.subgraph(S).edges)
                for S in nx.connected_components(A)]

    def part(self,V,E):
        return self.factors(frozenset(V),frozenset(e for e in E if set(e)<=set(V)))

    @lru_cache(None)
    def extrema(self,F):
        G = nx.Graph()
        G.add_edges_from(F)
        L = []
        for sign in (-1,1):
            for i,j in F:
                G[i][j]['weight'] = sign*self.cost[i,j]
            M = {edge(*e) for e in nx.max_weight_matching(G,maxcardinality=True)}
            assert 2*len(M)==len(G)
            L.append((sum(self.cost[e] for e in M),M))
        return L

    def gap(self,F):
        lo,hi = self.extrema(F)
        return hi[0]-lo[0]

    def poly(self,F,a):
        d = self.gap(F)
        assert d+1<P
        lo = self.extrema(F)[0][0]
        V = set().union(*F)
        vals = []
        for t in range(1,d+2):
            w = {e:a[e]*pow(t,self.cost[e],P)%P for e in F}
            vals.append(pf(V,w)*pow(t,-lo,P)%P)
        return [sum(x*y for x,y in zip(row,vals))%P for row in transform(d)]

    def ends(self,F):
        return [({e:int(e in M) for e in self.E},
                 lambda a,j=i:self.poly(F,a)[j],1)
                for i,(_,M) in zip([0,-1],self.extrema(F))]

    def split(self,F,e):
        V = set().union(*F)
        return self.part(V,F-{e}), self.part(V-set(e),F)

    def pair(self,F,G):
        """Return (point, predicate, degree bound) on two atoms."""
        self.calls += 1
        assert F!=G
        if not F-G:
            F,G = G,F
        e = min(F-G)
        H = next(factors for factors in self.split(F,e)
                 if factors is not None and G not in factors)
        tests = self.ends(F)+self.ends(G)
        tests.extend(self.pair(A,G) for A in H)
        a = merge(tests)
        def ok(w):
            f,g = self.poly(F,w),self.poly(G,w)
            return f[0] and f[-1] and g[0] and g[-1] and coprime(f,g)
        bound = self.gap(F)+self.gap(G)+4
        assert bound<P
        for x in range(bound+1):
            a[e] = x
            if ok(a):
                return a,ok,bound
        raise AssertionError('pair')

    def simple(self,F):
        d = self.gap(F)
        if not d:
            return self.ends(F)[0]
        e = min(F)
        A,B = self.split(F,e)
        assert A is not None and B is not None
        tests = self.ends(F)
        for H in A+B:
            tests.extend(self.ends(H))
        tests.extend(self.pair(I,J) for I in A for J in B)
        a = merge(tests)
        def ok(w):
            f = self.poly(F,w)
            deriv = [j*f[j]%P for j in range(1,len(f))]
            return f[0] and f[-1] and coprime(f,deriv)
        bound = 2*d+2
        assert bound<P
        for x in range(bound+1):
            a[e] = x
            if ok(a):
                return a,ok,bound
        raise AssertionError('simple')

    def solve(self,graphs):
        atoms = set()
        for V,E in graphs:
            parts = self.part(V,E)
            assert parts is not None
            atoms.update(parts)
        tests = [self.simple(F) for F in atoms]
        tests.extend(self.pair(F,G) for F,G in combinations(atoms,2))
        for e in self.E:
            tests.append(({j:1 for j in self.E},lambda a,e=e:a[e],1))
        return merge(tests) if tests else {},atoms


def exhaustive(F,cost,a):
    def visit(L):
        if not L:
            yield 0,1
            return
        for j,v in enumerate(L[1:]):
            e = L[0],v
            if e in F:
                for d,b in visit([u for u in L[1:] if u!=v]):
                    yield d+cost[e],(-1)**j*b*a[e]%P
    terms = list(visit(sorted(set().union(*F))))
    lo,hi = min(terms)[0],max(terms)[0]
    out = [0]*(hi-lo+1)
    for d,x in terms:
        out[d-lo] = (out[d-lo]+x)%P
    return lo,out,{d for d,x in terms}


def tests():
    E = frozenset(combinations(range(6),2))
    red = {e:int(e in {(0,1),(2,3)}) for e in E}
    G = [(range(6),E),(range(6),E-{(0,2)}),(range(4),E),(range(2,6),E)]
    for cost in [red,{e:sum(e)%3-1 for e in E}]:
        L = Lines(E,cost)
        point,atoms = L.solve(G)
        out = []
        for F in atoms:
            lo,f,_ = exhaustive(F,cost,point)
            assert lo==L.extrema(F)[0][0] and f==L.poly(F,point) and f[0] and f[-1]
            assert coprime(f,[i*f[i]%P for i in range(1,len(f))])
            assert all(coprime(f,g) for g in out)
            out.append(f)
        assert all(point.values())
        print('degrees and recursive calls',sorted(len(f)-1 for f in out),L.calls)
    a = {e:1+int(e==(0,3)) for e in E}
    assert exhaustive(E,red,a)==(0,[1,0,1],{0,1,2})
    print('squarefree with a cancelled feasible middle coefficient')


if __name__=='__main__':
    tests()
