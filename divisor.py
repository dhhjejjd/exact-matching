"""Primitive Plucker degrees for nested sets. Integer labels, see divisor.md."""
from itertools import combinations
from functools import lru_cache
from random import Random
import networkx as nx
from hankel import components
from pencil import certified_factor, extrema, pm


def parity(order):
    return (-1)**sum(u>v for i,u in enumerate(order) for v in order[i+1:])


def product(a,b):
    if not a[0] or not b[0]:
        return (0,())
    return a[0]*b[0],tuple(sorted(a[1]+b[1]))


def parallel(p,q):
    return product(p[0],q[1])==product(p[1],q[0])


def kernels(G,allowed):
    # Record dimensions and, in dimension one, an endpoint direction.
    V = set(G)
    order = sorted(G)
    @lru_cache(None)
    def entry(i,j):
        if i==j:
            return (0,())
        parts = components(G,V-{i,j})
        if parts is None:
            return (0,())
        blocks = tuple(sorted(tuple(sorted(S)) for S in parts))
        sign = (-1)**(order.index(i)+order.index(j))*(1 if i<j else -1)
        return sign*parity(sum(blocks,())),blocks

    out = {}
    for S in components(G,V):
        lo,hi = extrema(G.subgraph(S))
        if lo==hi:
            continue
        u,v = next((i,j) for i,j in combinations(sorted(S),2)
                   if G.has_edge(i,j) and pm(G.subgraph(S-{i,j})))
        line = None
        dim = 2
        for j in V-allowed:
            w = (entry(u,j),entry(v,j))
            if not any(z[0] for z in w):
                continue
            if line is None:
                dim,line = 1,w
            elif not parallel(line,w):
                dim = 0
                break
        if dim:
            out[S] = (dim,line,hi-lo)
    return out


def arc_cost(G,R,C,sign,shift):
    arcs = [(u,v) for u in R for v in G[u]]
    costs = [G[u][v]['red']+shift.get(v,0) for u,v in arcs]
    limit = len(G)*max(map(abs,costs),default=0)
    bonus = 2*limit+1
    profit = [bonus*(1+int(v in C))-sign*w for (u,v),w in zip(arcs,costs)]
    val = bonus*(len(R)+len(C))-certified_factor(G,arcs,profit)
    return val if val<=limit else None


def primitive(G,X,J,trace=None,shift=None):
    V,X,J = set(G),set(X),set(J)
    if not J<=X<=V or not pm(G):
        raise ValueError('nested sets and perfect matching required')
    R,C = V-J,V-X
    a = arc_cost(G,R,C,1,shift or {})
    if a is None:
        raise ValueError('dependent input columns on X')
    raw = -arc_cost(G,R,C,-1,shift or {})-a
    H = G.subgraph(R).copy()
    d = len(R)-2*len(nx.max_weight_matching(H,maxcardinality=True))
    for k in range(d):
        t = max(V,default=-1)+1+k
        H.add_node(t)
        for i in R-C:
            H.add_edge(i,t,red=0)
    assert pm(H)
    left,right = kernels(G,R),kernels(H,C)
    cancel = 0
    for S in left.keys()|right.keys():
        m,p,s = left.get(S,(0,None,0))
        n,q,t = right.get(S,(0,None,0))
        k = min(m,n)
        if m==n==1 and parallel(p,q):
            k = 0
        if trace is not None:
            trace.add((m,n,k))
        cancel += (m+n-k)*max(s,t)
    assert raw>=cancel
    return raw-cancel


def motion(G,X,J):
    # Build a pivot set by forbidding omissions outside X, then
    # greedily adding compulsory heads.
    V = set(G)
    R,C = V-J,V-X
    for x in sorted(X):
        if arc_cost(G,R,C|{x},1,{}) is not None:
            C.add(x)
    I = V-C
    a = arc_cost(G,R,C,1,{})
    if a is None:
        raise ValueError('dependent input columns on X')
    H = nx.DiGraph()
    H.add_nodes_from(X)
    for i in I:
        for x in X-I:
            b = arc_cost(G,R,(C-{x})|{i},1,{})
            if b is not None:
                H.add_edge(i,x,d=b-a)
                H.add_edge(x,i,d=a-b)
    p = {}
    for i in H:
        if i in p:
            continue
        p[i] = 0
        for u,v in nx.bfs_edges(H,i):
            p[v] = p[u]+H[u][v]['d']
    return p if primitive(G,X,J,shift=p)==0 else None


def direct(G,X,J):
    # Independent signed polynomial gcd over Z[t, edge variables].
    from sympy.polys.rings import ring
    from sympy import ZZ
    ring0,t,*z = ring('t,'+','.join('x'+str(i) for i in range(G.size())),ZZ)
    M = {}
    for (i,j),x in zip(G.edges,z):
        M[i,j] = x*t**G[i][j]['red']
        M[j,i] = -M[i,j]
    rows = sorted(set(G)-J)
    @lru_cache(None)
    def det(cols):
        if not cols:
            return ring0.one
        i = rows[-len(cols)]
        return sum(((-1)**k*M[i,j]*det(cols[:k]+cols[k+1:])
                    for k,j in enumerate(cols) if (i,j) in M),ring0.zero)
    g = ring0.zero
    high = -1
    polys = []
    for U in combinations(X,len(J)):
        f = det(tuple(sorted(set(G)-set(U))))
        if f:
            polys.append((set(U),f))
            high = max(high,f.degree(0))
            g = g.gcd(f)
    if high<0:
        return None
    # Independent slope equations on ALL bases after exact division.
    from sympy import Matrix
    eq = []
    for U,f in polys:
        degrees = {m[0] for m in f.exquo(g)}
        if len(degrees)>1:
            return high-g.degree(0),False
        eq.append([1]+[int(i in U) for i in sorted(X)]+[degrees.pop()])
    A = Matrix(eq)
    return high-g.degree(0),A.rank()==A[:,:-1].rank()


if __name__=='__main__':
    rng = Random(933)
    seen = set()
    total = 0
    def verify(G,X,J):
        global total
        expected = direct(G,X,J)
        if expected is None:
            return
        got = primitive(G,X,J,seen)
        assert got==expected[0],(list(G.edges(data=True)),X,J,got,expected)
        assert (motion(G,X,J) is not None)==expected[1]
        total += 1

    for n in (4,6,8):
        for _ in range(24):
            G = nx.Graph()
            for i,j in combinations(range(n),2):
                if i//2==j//2 or rng.randrange(4)==0:
                    G.add_edge(i,j,red=rng.randrange(2))
            for _ in range(3):
                X = {i for i in G if rng.randrange(3)}
                J = {i for i in X if rng.randrange(2)}
                verify(G,X,J)
    # Vary which endpoints of a common prime are pinned.
    for i in range(4):
        for j in range(4):
            G = nx.Graph()
            for v in range(4):
                G.add_edge(v,(v+1)%4,red=v%2)
            G.add_edge(4,5,red=0)
            G.add_edge(i,4,red=0)
            verify(G,{4,5,j},{4,5})
            verify(G,{4,5,j},{4})
            verify(G,{4,5},{4,5})
            verify(G,{4,5},{4})
            verify(G,set(G),set())
            G.add_edge(5,(i+1)%4,red=1)
            verify(G,{4,5},{4,5})
            verify(G,{4,5,j},{4,5})
    print('signed gcd and motion checks',total,'kernel triples',sorted(seen))
    assert len(seen)==9

