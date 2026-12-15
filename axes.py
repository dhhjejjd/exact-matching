"""Mixed omitted directions, Python 3.10+, NetworkX. See axes.md."""
from itertools import combinations
from functools import lru_cache
from random import Random
import networkx as nx
from pencil import rank, fast_endpoint, eligible


def split(G,Y,U):
    H = nx.Graph()
    Y1,omit = set(),set()
    for v in G:
        if v in U:
            omit.update([(v,0),(v,1),(v,2)])
            H.add_edges_from([((v,2),(v,c)) for c in (0,1)],red=0)
            Y1.add((v,2))
            if v in Y:
                Y1.update([(v,0),(v,1)])
        elif v in Y:
            Y1.add((v,0))
    for u,v,d in G.edges(data=True):
        c = d['red']
        H.add_edge((u,c if u in U else 0),(v,c if v in U else 0),red=c)
    return H,Y1,omit


def closure_rank(G,Y,U,backend=fast_endpoint):
    """Dimension of the invariant span after adjoining the axes U."""
    if not U:
        return rank(G,Y,backend)
    H,Y1,F = split(G,Y,U)
    return rank(H,Y1,backend,omit=F)+len(U)


def projected(G,Y,U,backend=fast_endpoint):
    """Exact if at most one omitted vertex fails the eligibility test."""
    U = set(U)
    D = U-eligible(G,Y)
    if len(D)>1:
        raise ValueError('more than one mixed omission')
    h = rank(G,Y,backend,omit=U-D)+len(U-D)
    if D and closure_rank(G,Y,U,backend)>h:
        h += 1
    return h-len(U)


def bounds(G,Y,U,backend=fast_endpoint):
    """Return certified lower and upper bounds, exact when equal."""
    @lru_cache(None)
    def f(S):
        return closure_rank(G,Y,S,backend)
    D = frozenset(U)
    S = frozenset()
    peeled = 0
    while D:
        for u in sorted(D):
            if f(S|{u})-f(S)<=1:
                S = S|{u}
                D = D-{u}
                break
            if f(S|D)>f(S|(D-{u})):
                D = D-{u}
                peeled += 1
                break
        else:
            break
    base = f(S)+peeled-len(U)
    return max(0,base+int(bool(D))),base+min(len(D),f(S|D)-f(S))


def direct(G,Y,U):
    # Symbolic verification via Krylov columns over a rational function field.
    from sympy import Matrix, symbols, eye
    from sympy.polys.matrices import DomainMatrix
    n = len(G)
    A,B = Matrix.zeros(n),Matrix.zeros(n)
    for (i,j),a in zip(G.edges,symbols('a:'+str(G.size()))):
        A[i,j],A[j,i] = a,-a
        if G[i][j]['red']:
            B[i,j],B[j,i] = a,-a
    def dim(M):
        return DomainMatrix.from_Matrix(M).rank()
    I = eye(n)
    inv = A.adjugate()
    T = inv*B
    def close(M):
        while True:
            N = M.row_join(T*M)
            _,cols = DomainMatrix.from_Matrix(N).rref()
            if len(cols)==M.cols:
                return M
            M = N[:,list(cols)].applyfunc(lambda a:a.expand())
    W = close(inv[:,sorted(Y)])
    S = W.row_join(I[:,sorted(U)])
    _,cols = DomainMatrix.from_Matrix(S).rref()
    S = S[:,list(cols)]
    return close(S).cols,S.cols-len(U)


if __name__=='__main__':
    from pencil import symbolic,endpoint
    E = [(0,1),(0,2),(0,4),(0,5),(1,2),(1,4),(1,5),(2,3),(2,5),(3,4),(4,5)]
    for red,want in [({0,6,8,9},2),({1,2,6,7,10},3)]:
        H = nx.Graph()
        H.add_weighted_edges_from([(a,b,int(j in red)) for j,(a,b) in enumerate(E)],weight='red')
        profile = [closure_rank(H,{0},S,endpoint) for S in [set()]+[{i} for i in range(6)]]
        projected_rank = symbolic(H,{0},{1,2})
        print('all singleton closures',profile,'projected',projected_rank)
        assert profile==[3]+[6]*6 and projected_rank==want
        from sympy import Matrix,eye
        A,B = Matrix.zeros(6),Matrix.zeros(6)
        for j,(u,v) in enumerate(E):
            A[u,v]=j+1
            B[u,v]=int(j in red)*(j+1)
        A = A-A.T
        B = B-B.T
        T = A.inv()*B
        F = A.inv()[:,0]
        W = Matrix.hstack(F,T*F,T*T*F)
        assert A.det()%101
        def mod(x):
            a,b = map(int,x.as_numer_denom())
            return a*pow(b,-1,101)%101
        residues = [mod(Matrix.hstack(W,e,T*e,T*T*e).det()) for e in [eye(6)[:,i] for i in range(6)]]
        print('mod 101',residues)
        assert all(residues)
    G = nx.Graph()
    G.add_weighted_edges_from([(0,1,1),(0,2,1),(1,2,0),(1,3,1),(2,3,1)],weight='red')
    for U in [set(),{1},{2},{1,2}]:
        h,p = direct(G,{0},U)
        assert h==closure_rank(G,{0},U)
        assert p==symbolic(G,{0},U)
        print('axes',sorted(U),'invariant',h,'projected',p)
    rng = Random(135)
    tests = mixed = 0
    for trial in range(60):
        n = 4 if trial<52 else 6
        G = nx.empty_graph(n)
        G.add_edges_from((i,i+1) for i in range(0,n,2))
        G.add_edges_from(e for e in combinations(G,2) if rng.random()<.35)
        for i,j in G.edges:
            G[i][j]['red'] = rng.randrange(2)
        Y = set(rng.sample(range(n),trial%(n+1)))
        U = set(rng.sample(range(n),rng.randint(1,n)))
        h,p = direct(G,Y,U)
        assert h==closure_rank(G,Y,U)
        lo,hi = bounds(G,Y,U,endpoint)
        assert lo<=p<=hi
        S = U-eligible(G,Y)
        if len(S)>1:
            U = (U-S)|{min(S)}
        mixed += bool(U-eligible(G,Y))
        assert projected(G,Y,U)==symbolic(G,Y,U)
        tests += 1
    print('random cases',tests,'with one mixed omission',mixed)

