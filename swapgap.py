"""Same counting and shifted-degree data, different static rank. See swapgap.md."""
from collections import Counter
from functools import lru_cache
from random import Random
import networkx as nx
import numpy as np

P = 1000003


def make(m,high):
    G = nx.DiGraph()
    G.add_node(0)
    def node():
        v = len(G)
        G.add_node(v)
        return v
    def edge(i,j,c=0):
        assert not G.has_edge(i,j)
        G.add_edge(i,j,red=int(c))
    def fork(u):
        a,v = node(),node()
        edge(u,v)
        edge(u,a,1)
        edge(a,v)
        return v
    if m==0:
        f,g = fork(0),fork(0)
        out = [node() for _ in range(3)]
        for i,v in enumerate(out):
            swap = high and i==2
            edge(f,v,not swap)
            edge(g,v,swap)
    else:
        channels = []
        for j in range(m):
            u = 0
            for _ in range(max(1,m*j)):
                v = node()
                edge(u,v,j>0)
                u = v
            channels.append(u)
        b = node()
        out = [node() for _ in range(m*m)]
        for u in channels:
            for v in [b]+out:
                edge(u,v)
        for t in range(1,m):
            for i,u in enumerate(out):
                swap = high and t<=i%m
                v = node()
                edge(u,v,swap)
                edge(b,v,not swap)
                out[i] = v
            if t<m-1:
                b = fork(b)
    assert nx.is_directed_acyclic_graph(G)
    for u in out:
        edge(u,0)
    assert nx.is_strongly_connected(G)
    return G,out


def counts(G):
    # Paths, including the empty one. The last row also counts full matchings.
    F = [Counter() for _ in G]
    F[0][0] = 1
    full = Counter({0:1})
    for i in G:
        for j in G[i]:
            assert not j or i<j
            target = F[j] if j else full
            for k,a in F[i].items():
                target[k+G[i][j]['red']] += a
    return F+[full]


def permanent(G):
    # Independent deletion counts directly from the bipartite adjacency.
    @lru_cache(None)
    def visit(rows,cols):
        if not rows:
            return Counter({0:1})
        i = min(rows,key=lambda u:len(cols&({u}|set(G[u]))))
        result = Counter()
        for j in cols&({i}|set(G[i])):
            c = 0 if i==j else G[i][j]['red']
            for k,v in visit(rows-{i},cols-{j}).items():
                result[k+c] += v
        return result
    V = frozenset(G)
    return [visit(V-{i},V-{0}) for i in G]+[visit(V,V)]


def eliminate(M):
    A = M.copy()%P
    r = 0
    for j in range(A.shape[1]):
        nz = np.flatnonzero(A[r:,j])
        if not len(nz):
            continue
        k = r+nz[0]
        A[[r,k]] = A[[k,r]]
        A[r] = A[r]*pow(int(A[r,j]),-1,P)%P
        other = A[:,j].copy()
        other[r] = 0
        A = (A-other[:,None]*A[r])%P
        r += 1
    return r,A


def signed(G,out,d):
    # Evaluate f M=e_0^T after removing returns. det M is constant.
    # Use modular elimination, independent of the path recurrence.
    n = len(G)
    rng = Random(178+n)
    A,B = [np.zeros((n,n),dtype=np.int64) for _ in range(2)]
    for i in G:
        A[i,i] = rng.randrange(1,P)
        for j in G[i]:
            if j:
                (B if G[i][j]['red'] else A)[i,j] = rng.randrange(1,P)
    values = []
    for z in range(d+1):
        M = np.column_stack(((A+z*B).T,np.eye(n,dtype=np.int64)[:,0]))
        r,T = eliminate(M)
        assert r==n
        values.append(T[out,-1])
    return eliminate(np.array(values))[0]


def cut_checks():
    from itertools import combinations
    from sympy import Matrix,symbols,expand
    from sympy.polys.matrices import DomainMatrix
    z = symbols('z')
    def rank(M):
        return DomainMatrix.from_Matrix(M).rank()
    def coeff(rows):
        return Matrix([[expand(f).coeff(z,i) for i in range(4)] for f in rows])
    for trial in range(3):
        x = iter(symbols('x:60'))
        A = Matrix.diag(*[next(x) for _ in range(6)])
        A[0,1],A[0,2],A[1,2] = next(x),next(x),z*next(x)
        A[3,4],A[4,3],A[4,5] = next(x),next(x),next(x)
        A[5,0] = z*next(x)
        arcs = [(0,3,0),(1,3,trial%2),(2,4,1),(2,5,trial//2)]
        for i,j,k in arcs:
            A[i,j] = next(x)*z**k
        U = A[:3,:3].adjugate()
        D = A[3:,3:].adjugate()
        X = [0,1,2] if trial else [0,1]
        B = coeff([U[0,i]*z**k for i,j,k in arcs])
        H = D[[j-3 for i,j,k in arcs],X]
        best = max(len(S) for k in range(len(X)+1)
                   for S in combinations(range(len(arcs)),k)
                   if k==0 or rank(B[list(S),:])==rank(H[list(S),:])==k)
        actual = coeff([A.minor_submatrix(j+3,0).det() for j in X])
        assert rank(actual)==best
    print('cut comparisons passed')


if __name__=='__main__':
    cut_checks()
    for m in (0,2,3,4):
        d = m*m-1 if m else 2
        data = []
        for high in (False,True):
            G,out = make(m,high)
            F = counts(G)
            if m<=2:
                assert F==permanent(G)
            assert all(set(F[i])==set(range(d+1)) for i in out)
            h = signed(G,out,d)
            assert h==(d+1 if high else (2*m-1 if m else 2))
            data.append((set(G.edges),F,h))
        assert data[0][:2]==data[1][:2]
        print('degree',d,'pairs',len(G),'ranks',*[a[2] for a in data])

