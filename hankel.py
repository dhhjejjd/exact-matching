"""Mixed Hankel ranks for generic red-blue matching pencils.
Uses the certified LP in pencil.py; see hankel.md for the runtime distinction.
"""
from itertools import combinations
from random import Random
import networkx as nx
from pencil import pm, extrema, certified_factor


def charge(G,X,Y,c,j):
    # Minimum color cost plus j per missing arc, with required heads/tails.
    N = len(G)
    bonus = N*(abs(j)+1)+1
    arcs = [(u,v) for u in G for v in G[u]]
    profit = [bonus*((u not in Y)+(v not in X))+j-int(G[u][v]['red']==c)
              for u,v in arcs]
    return bonus*(2*N-len(Y)-len(X))+N*j-certified_factor(G,arcs,profit)


def components(G,S):
    H = G.subgraph(S)
    if not pm(H):
        return None
    F = nx.Graph()
    F.add_nodes_from(S)
    for a,b in H.edges:
        if pm(G.subgraph(S-{a,b})):
            F.add_edge(a,b)
    return set(map(frozenset,nx.connected_components(F)))


def hankel(G,X,Y):
    V,X,Y = set(G),set(X),set(Y)
    full = components(G,V)
    if full is None:
        raise ValueError('perfect matching required')
    if not X or not Y:
        return 0
    lo,hi = extrema(G)
    ans = 0
    for c,limit in enumerate([len(V)-2*hi,2*lo]):
        if limit:
            ans += limit-charge(G,X,Y,c,0)
    exposed = {C:set() for C in full}
    for u,v in combinations(X|Y,2):
        after = components(G,V-{u,v})
        if after is not None:
            for C in full-after:
                exposed[C].update([(u,v),(v,u)])
    for C,pairs in exposed.items():
        a,b = extrema(G.subgraph(C))
        if any(i in X and j in X for i,j in pairs) and any(
                i in Y and j in Y for i,j in pairs):
            ans += 2*(b-a)
        elif any(i in X and j in Y for i,j in pairs):
            ans += b-a
    return ans


def normalized(G,X,Y):
    """Hankel ranks of J / (t^a (t-1)^(n-a)), a=0,...,n."""
    n = len(G)//2
    lo,hi = extrema(G)
    def pole(c,b,j):
        return 2*b-charge(G,X,Y,c,j)
    return [pole(0,n-hi,n-hi-a)+pole(1,lo,lo-n+a) for a in range(n+1)]


def direct(G,X,Y):
    # Exact, independent signed polynomial minors of L. Small graphs only.
    from functools import lru_cache
    from sympy.polys.rings import ring
    from sympy import ZZ
    R,t,*z = ring('t,'+','.join('x'+str(i) for i in range(G.size())),ZZ)
    M = {}
    for (i,k),x in zip(G.edges,z):
        M[i,k] = x*(t-int(G[i][k]['red']))
        M[k,i] = -M[i,k]

    @lru_cache(None)
    def det(rows,cols):
        if not rows:
            return R.one
        return sum(((-1)**i*M[rows[0],k]*det(rows[1:],cols[:i]+cols[i+1:])
                    for i,k in enumerate(cols) if (rows[0],k) in M),R.zero)

    V = tuple(G)
    g = det(V,V)
    common = g
    # Pole of each minor and its cardinality penalty at either endpoint.
    def val(f,c):
        return min(m[0] for m in (f if not c else f.compose(t,t+1)))
    base = [val(g,c) for c in (0,1)]
    penalties = range(-len(G)//2,len(G)+1)
    best = [dict.fromkeys(penalties,0) for _ in base]
    for k in range(1,min(len(X),len(Y))+1):
        for I in combinations(X,k):
            for J in combinations(Y,k):
                f = det(tuple(i for i in V if i not in J),tuple(i for i in V if i not in I))
                if f:
                    common = common.gcd(f)
                    for c,b in enumerate(base):
                        r = b-val(f,c)
                        for j in penalties:
                            best[c][j] = max(best[c][j],r-j*k)
    for c,b in enumerate(base):
        for j,r in best[c].items():
            assert b-charge(G,X,Y,c,j)==r
    return g.degree(0)-common.degree(0)


if __name__ == '__main__':
    rng = Random(123)
    count = 0
    for N in (4,6,8):
        for trial in range(15):
            G = nx.Graph()
            G.add_nodes_from(range(N))
            for i,k in combinations(G,2):
                if i//2==k//2 or rng.randrange(4)==0:
                    G.add_edge(i,k,red=rng.randrange(2))
            for _ in range(3):
                X,Y = ({i for i in G if rng.randrange(2)} for _ in range(2))
                assert hankel(G,X,Y)==direct(G,X,Y)
                count += 1
    G = nx.Graph()
    for i,k in [(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(2,3)]:
        G.add_edge(i,k,red=int({i,k}=={2,3}))
    assert hankel(G,{0},{1})==direct(G,{0},{1})
    print(count,'mixed cases plus two triangles')
    for red in [{0,6,8,9},{1,2,6,7,10}]:
        G = nx.Graph()
        for k,e in enumerate('01 02 04 05 12 14 15 23 25 34 45'.split()):
            G.add_edge(*map(int,e),red=int(k in red))
        assert components(G,set(G))=={frozenset(G)} and extrema(G)==(0,3)
        assert all(pm(G.subgraph(set(G)-{u,v})) for u,v in G.edges)
        assert hankel(G,{0,3,4,5},{0})==direct(G,{0,3,4,5},{0})==3
        assert min(normalized(G,{0,3,4,5},{0}))==(2 if 0 in red else 3)
    print('axes pair verified')
    G = nx.Graph()
    for i in range(6):
        G.add_edge(i,(i+1)%6,red=i%2)
    assert hankel(G,{1,5},{0})==direct(G,{1,5},{0})==3
    assert normalized(G,{1,5},{0})==[3]*4
    print('cycle gap verified')

