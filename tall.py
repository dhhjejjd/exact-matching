"""Leading monomials of mixed determinantal divisors. See tall.md."""
from itertools import combinations
from functools import lru_cache
from random import Random
import networkx as nx
from pencil import certified_factor


def leading(G,R,C,cost,trace=None):
    R,C = frozenset(R),frozenset(C)
    edges = sorted(tuple(sorted(e)) for e in G.edges)
    @lru_cache(None)
    def rank(S,T):
        arcs = [(i,j) for i in S for j in G[i] if j in T]
        return certified_factor(G,arcs,[1]*len(arcs))
    n = len(C)
    if rank(R,C)!=n:
        raise ValueError("full column rank required")
    @lru_cache(None)
    def basis(S):
        B = frozenset()
        for i in sorted(S):
            if rank(B|{i},C)>len(B):
                B = B|{i}
        return B
    @lru_cache(None)
    def initial(B):
        assert len(B)==n
        arcs = [(i,j) for i in B for j in G[i] if j in C]
        def value(w):
            bonus = 1+2*n*max(map(abs,w.values()),default=0)
            p = [bonus-w[tuple(sorted(e))] for e in arcs]
            return n*bonus-certified_factor(G,arcs,p)
        w = {e:cost[e]*3**len(edges)+3**k for k,e in enumerate(edges)}
        return value(w)%3**len(edges)

    def choose(i,j):
        # Return a minor whose leading exponent at ij belongs to the gcd,
        # or None when the gcd is independent of ij.
        rows = {u for u,v in [(i,j),(j,i)] if u in R and v in C}
        D = R-rows
        q = n-rank(D,C)
        if q==0:
            return None
        if q==len(rows):
            if trace is not None:
                trace.add('forced'+str(q))
            return basis(R)
        assert rows=={i,j} and q==1
        L = frozenset(x for x in C if rank(D,C-{x})==n-1)
        active = [u for u in (i,j) if rank(D|{u},C)==n]
        if len(active)==1:
            if trace is not None:
                trace.add('single')
            return basis(D|set(active))
        if i not in L or j not in L:
            return None
        K = D&L
        dim = 2+rank(K|rows,L-rows)-rank(K,L)
        if trace is not None:
            trace.add('pair'+str(dim))
        return basis(D|{i}) if dim==2 else None

    result = {}
    for k,e in enumerate(edges):
        B = choose(*e)
        result[e] = 0 if B is None else (initial(B)//3**k)%3
    return result


def degree(G,X,J):
    """Connected supported graph, red-blue costs, independent columns J."""
    from divisor import arc_cost
    from hankel import components
    from pencil import pm,extrema
    V = set(G)
    R,C = V-J,V-X
    if components(G,V)!={frozenset(V)}:
        raise ValueError("connected supported graph required")
    if not J:
        return 0
    a = arc_cost(G,R,C,1,{})
    if a is None:
        raise ValueError("dependent columns")
    if any(pm(G.subgraph(V-{u,v})) for u,v in combinations(J,2)):
        raw = -arc_cost(G,R,C,-1,{})-a
        def low(s):
            cost = {tuple(sorted(e)):s*G.edges[e]['red'] for e in G.edges}
            return sum(cost[e]*m for e,m in leading(G,R,C,cost).items())
        return raw+low(1)+low(-1)
    H = G.subgraph(R).copy()
    new = set(range(max(V)+1,max(V)+1+len(J)))
    H.add_nodes_from(new)
    for u in new:
        for v in X-J:
            H.add_edge(u,v,red=0)
    ans = 0
    for S in components(H,set(H)):
        if S&new:
            lo,hi = extrema(H.subgraph(S))
            ans += hi-lo
    return ans


def direct(G,R,C):
    from sympy.polys.rings import ring
    from sympy import ZZ
    edges = sorted(tuple(sorted(e)) for e in G.edges)
    P,*variables = ring(','.join('x'+str(i) for i in range(len(edges))),ZZ)
    M = {}
    for (u,v),z in zip(edges,variables):
        M[u,v],M[v,u] = z,-z
    cols = sorted(C)
    @lru_cache(None)
    def det(rows):
        if not rows:
            return P.one
        j = cols[-len(rows)]
        return sum(((-1)**k*M[i,j]*det(rows[:k]+rows[k+1:])
                    for k,i in enumerate(rows) if (i,j) in M),P.zero)
    g = P.zero
    for B in combinations(sorted(R),len(C)):
        g = g.gcd(det(B))
    return g


if __name__=='__main__':
    rng = Random(392)
    trace = set()
    count = 0
    def check(G,R,C):
        global count
        g = direct(G,R,C)
        if not g:
            return
        edges = sorted(tuple(sorted(e)) for e in G.edges)
        c = {e:rng.randrange(-2,3) for e in edges}
        for sign in (1,-1):
            w = {e:sign*c[e] for e in edges}
            ref = min(g,key=lambda m:(sum(w[e]*a for e,a in zip(edges,m)),m[::-1]))
            got = leading(G,R,C,w,trace)
            assert ref==tuple(got.values()),(edges,R,C,g,ref,got)
            count += 1

    for _ in range(125):
        G = nx.gnm_random_graph(7,rng.randrange(5,12),seed=rng)
        R = set(rng.sample(range(7),rng.randrange(4,8)))
        C = set(rng.sample(range(7),rng.randrange(2,len(R)+1)))
        check(G,R,C)
    for t in range(1,5):
        G = nx.complete_graph(t+2)
        check(G,set(G),set(range(t+1)))
        check(G,set(G),set(range(t+2)))
    G = nx.Graph([(0,1),(1,2),(2,3),(3,0),(0,4),(1,5),(4,6),(5,6)])
    check(G,set(range(6)),{0,1,2,3,6})
    for n in (3,4):
        G = nx.Graph([(0,1),(0,2),(2,4),(1,3),(3,4),(0,4)])
        R = {0,1,2,3}
        if n==4:
            G.add_edges_from([(1,5),(4,6),(5,6)])
            R.add(6)
        check(G,R,(set(G)-R)|{0,1})
    assert {'pair2','pair3','pair4'}<=trace
    print('initial monomials',count,sorted(trace))
    from divisor import direct as chart
    cases = 0
    for _ in range(10):
        G = nx.cycle_graph(6)
        G.add_edges_from(rng.sample(list(nx.non_edges(G)),3))
        for e in G.edges:
            G.edges[e]['red'] = rng.randrange(2)
        for J in [{0},{0,1},{0,2},{0,1,2}]:
            X = set(rng.sample(range(6),4))
            ref = chart(G,X,J)
            if ref is not None:
                assert degree(G,X,J)==ref[0]
                cases += 1
    print('primitive degrees',cases)

