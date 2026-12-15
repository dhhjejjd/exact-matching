"""Exact rational affine-floor scan. Python 3.10+, NetworkX and SymPy."""
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
import networkx as nx
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form


def words(R):
    # At a crossing the right-hand floor convention is used.
    cuts = sorted({F(i,j) for j in range(1,R+1) for i in range(j+1)} | {F(0),F(1)})
    slopes = cuts[:-1]+[(a+b)/2 for a,b in zip(cuts,cuts[1:])]
    for a in slopes:
        for b in sorted({(-a*x)%1 for x in range(R+1)}):
            yield a, b, tuple((a*x+b)//1 for x in range(R+1))


class Scan:
    def __init__(self,G,lattice_rows=None):
        self.G = G.copy()
        self.E = list(G.edges)
        self.w = [G[u][v]['w'] for u,v in self.E]
        row = self.opt(self.w)
        self.lo = self.dot(row,self.w)
        self.R = self.dot(self.opt(self.w,-1),self.w)-self.lo
        rows = [row]
        while True:
            B = Matrix(rows)
            found = False
            for z in B.nullspace():
                for sign in (1,-1):
                    v = self.opt(list(z)[1:],sign)
                    if self.dot(v,list(z)[1:])+z[0]:
                        rows.append(v)
                        found = True
                        break
                if found:
                    break
            if not found:
                break
        piv = B.rref()[1]
        T = B[:,list(piv)].inv()
        self.embed = Matrix.zeros(B.cols,B.rows)
        for j,i in enumerate(piv):
            self.embed[i,:] = T[j,:]
        self.x = [self.dot(v,self.w)-self.lo for v in rows]
        self.B = B
        self.H = hermite_normal_form(B)
        self.lattice_rows = lattice_rows

    def integral(self,z):
        # Sufficient fast path: integral coefficients in the same affine class.
        y = self.B*Matrix(z)
        if any(not t.is_integer for t in y):
            return False
        if hermite_normal_form(self.B.row_join(Matrix(list(map(int,y)))))==self.H:
            return True
        # Supply augmented lattice generators in self.E order for large graphs.
        if self.lattice_rows is None:
            self.lattice_rows = [[1]+[int(e in M) for e in self.E]
                for M in combinations(self.E,len(self.G)//2)
                if len({x for e in M for x in e})==len(self.G)]
        return all(sum(a*b for a,b in zip(row,z)).denominator==1
                   for row in self.lattice_rows)

    def opt(self,c,sign=1):
        den = lcm(*(F(x).denominator for x in c))
        for (u,v),x in zip(self.E,c):
            self.G[u][v]['obj'] = -sign*int(x*den)
        M = nx.max_weight_matching(self.G,maxcardinality=True,weight='obj')
        assert 2*len(M)==len(self.G)
        return [1]+[int((u,v) in M or (v,u) in M) for u,v in self.E]

    @staticmethod
    def dot(row,c):
        return sum(x*y for x,y in zip(row[1:],c))

    def run(self):
        good = {}
        for a,b,h in words(self.R):
            if h in good:
                continue
            z = list(map(F,self.embed*Matrix([h[x] for x in self.x])))
            c = [a*w-y for w,y in zip(self.w,z[1:])]
            offset = b-a*self.lo-z[0]
            if (self.dot(self.opt(c),c)+offset>=0 and
                self.dot(self.opt(c,-1),c)+offset<1 and self.integral(z)):
                good[h] = z
        return good


def brute(G):
    E = list(G.edges)
    rows = [[1]+[int(e in M) for e in E] for M in combinations(E,len(G)//2)
            if len({x for e in M for x in e})==len(G)]
    B = Matrix(rows)
    w = [G[u][v]['w'] for u,v in E]
    vals = [Scan.dot(v,w) for v in rows]
    R = max(vals)-min(vals)
    # Independent grid regression for these small spans.
    D = max(2,4*R*R)
    test = {tuple((i*x+j)//D for x in range(R+1))
            for i in range(D) for j in range(D)}
    assert test=={h for _,_,h in words(R)}
    rels = B.T.nullspace()
    return {h for h in test if all(sum(t*h[x-min(vals)] for t,x in zip(z,vals))==0
                                    for z in rels)}


def switches(gains):
    G = nx.Graph()
    for i,g in enumerate(gains):
        u = 4*i
        for j in range(4):
            G.add_edge(u+j,u+(j+1)%4,w=g if j==0 else 0)
    return G


def barrier(d):
    # Count states by switch type, after collapsing equal-weight singletons.
    k = d*(d-1)-1
    for p in range(d-1):
        m = 2*d-p-1
        assert p*(d+1)<k<m*d
        sums = {i*d+j*(d+1) for i,j in product(range(m+1),repeat=2)}
        assert k not in sums
        for a,b in product((0,d,d+1),repeat=2):
            assert len({x-a for x in sums} & {x-b for x in sums})>=2
        assert m>=d+1
        pairs = [(i,j) for i,j in product(range(m+1),repeat=2)
                 if i*d+j*(d+1)==d*(d+1)]
        assert pairs==[(0,d),(d+1,0)]
    assert all(i*d+j*(d+1)!=k for i,j in product(range(2*d+1),repeat=2))


if __name__=='__main__':
    cube = Scan(switches((1,1,1)))
    cube.B = Matrix([[1]+[int(bits[u//4]==int((u+v)%4==1))
                          for u,v in cube.E] for bits in product(range(2),repeat=3)
                     if sum(bits)%2==0])
    cube.H = hermite_normal_form(cube.B)
    assert cube.B.rank()==4
    # w/2 passes both residual extrema but is fractional on odd totals.
    assert not cube.integral([F(0)]+[F(x,2) for x in cube.w])
    graphs = [switches(g) for g in [(0,), (1,1,1), (1,4), (2,3)]]
    K = nx.complete_graph(6)
    for i,e in enumerate(K.edges):
        K.edges[e]['w'] = (i*i+3*i+5)%7-3
    graphs.append(K)
    for G in graphs:
        s = Scan(G)
        good = s.run()
        assert set(good)==brute(G)
        if s.R==5 and len(G)==8 and G[0][1]['w']==1:
            assert (0,0,0,0,1,1) in good
        print(len(G),s.R,len(good))
    for d in range(3,21):
        barrier(d)
    print('switch count checks passed')

