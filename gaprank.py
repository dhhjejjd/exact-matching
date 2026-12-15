"""gaprank.md. Python >=3.10, NetworkX, pencil.py and starweb.py.
Use consecutive integer labels starting at zero for input.
"""
from functools import lru_cache
from itertools import combinations, product
from random import Random
import networkx as nx
from pencil import pm, extrema
from starweb import P, independent, edge


def build(F):
    """Input with a perfect matching. Original target k becomes k+1."""
    assert pm(F)
    G = nx.create_empty_copy(F)
    for a,c in F.edges:
        if pm(F.subgraph(set(F)-{a,c})):
            G.add_edge(a,c,red=F[a][c]['red'])
    n = len(G)
    G.add_edge(n,n+1,red=1)
    x,r,s,y = range(n+2,n+6)
    parts = list(nx.connected_components(G))
    G.add_edge(x,r,red=0)
    for C in parts:
        a,c = min(edge(*e) for e in G.subgraph(C).edges)
        G.add_edge(x,a,red=G[a][c]['red'])
        G.add_edge(r,c,red=0)
    I = {}
    for i in set(G)-{x}:
        D = G.subgraph(set(G)-{x,i})
        if pm(D):
            I[i] = extrema(D)
    b = min(a for a,c in I.values())
    d = max(c for a,c in I.values())-b
    assert d>=1
    H = G.copy()
    H.add_edge(s,x,red=0)
    nxt = iter(range(n+6,n+10+16*d))
    roots = [s]
    for _ in range(2):
        u,v = next(nxt),next(nxt)
        H.add_edges_from([(u,v)]+[(u,i) for i in I],red=0)
        roots.append(v)
    S,A,B = paths = [[i] for i in roots]
    for path,m in zip(paths,[2*d,3*d,3*d]):
        for _ in range(m):
            i,j = next(nxt),next(nxt)
            H.add_edge(path[-1],i,red=1)
            H.add_edge(i,j,red=0)
            path.append(j)
        H.add_edge(path[-1],y,red=0)
    reference = A[:d]+B[:d]+A[2*d+1:]+B[2*d+1:]
    entering = {h+b-1:S[2*d-h] for h in range(d+2)}
    return H,y,b,d,reference+[A[d]],entering


def split(H,y):
    G = nx.Graph()
    port,rep = {},{}
    for v in H:
        t = H.degree(v)
        L = list(range(len(G),len(G)+(1 if v==y else 2*t-1)))
        nx.add_path(G,L,red=0)
        rep[v] = L[0]
        for j,u in enumerate(H[v]):
            port[v,u] = L[0 if v==y else 2*j]
    for i,j in H.edges:
        G.add_edge(port[i,j],port[j,i],red=H[i][j]['red'])
    return G,rep


def counts(G,V):
    if not V:
        return {0}
    i = min(V)
    return {G[i][j]['red']+c for j in V.intersection(G[i])
            for c in counts(G,V-{i,j})}


def rows(H,y,b,d,rng):
    """Direct signed recursion. Pivot at minimum degree in the remainder."""
    n = len(H)
    adj = [sum(1<<v for v in H[i]) for i in range(n)]
    w = {edge(i,j):rng.randrange(1,P) for i,j in H.edges}
    def bits(S):
        while S:
            e = S & -S
            yield e.bit_length()-1
            S -= e
    @lru_cache(None)
    def rec(S):
        if not S:
            return {0:1}
        i = min(bits(S),key=lambda v:(adj[v]&S).bit_count())
        out = {}
        for j in bits(adj[i]&S):
            l,h = edge(i,j)
            neg = (S & ((1<<h)-(2<<l))).bit_count()%2
            a = (-1 if neg else 1)*w[l,h]
            red = H[i][j]['red']
            for k,c in rec(S^(1<<i)^(1<<j)).items():
                out[k+red] = (out.get(k+red,0)+a*c)%P
        return out
    R = {}
    for u in set(H)-{y}:
        f = rec(((1<<n)-1)^(1<<u)^(1<<y))
        assert all(b<=k<=b+4*d for k in f)
        R[u] = [f.get(k,0) for k in range(b,b+4*d+1)]
    rec.cache_clear()
    return R


def check(F,rng):
    C = counts(F,set(F))
    H,y,b,d,B,S = build(F)
    assert C<=set(S)
    G,rep = split(H,y)
    assert max(dict(G.degree()).values())<=3
    red = [e for e in G.edges if G.edges[e]['red']]
    ends = {v for e in red for v in e}
    assert len(ends)==2*len(red) and G.subgraph(ends).size()==len(red)
    assert nx.is_connected(G)
    if nx.is_bipartite(F):
        assert nx.is_bipartite(G)
    for J,m in ((H,{v:v for v in H}),(G,rep)):
        assert not J.subgraph([m[v] for v in B+list(S.values())]).size()
        R = rows(J,m[y],b,d,rng)
        T = [R[m[i]] for i in B]
        assert len(independent(T))==len(B)==4*d+1
        assert all(not row[2*d] for row in T[:-1])
        for k,u in S.items():
            assert len(independent(T[:-1]+[R[m[u]]]))==4*d+int(k in C)
    return len(C),len(S)-len(C)


if __name__=='__main__':
    rng = Random(8459)
    a = b = 0
    for labels in product(range(3),repeat=6):
        F = nx.empty_graph(4)
        for e,c in zip(combinations(range(4),2),labels):
            if c:
                F.add_edge(*e,red=c-1)
        if pm(F):
            p,q = check(F,rng)
            a += p
            b += q
    print('four vertices, yes/no',a,b)
    for n in (0,2,6,8):
        F = nx.complete_graph(n)
        for i,j in F.edges:
            F[i][j]['red'] = int(i%2==0 and j==i+1)
        print('complete',n,check(F,rng))
    F = nx.cycle_graph(8)
    for i,j in F.edges:
        F[i][j]['red'] = int(i%2==0 and j==i+1)
    print('alternating cycle',check(F,rng))
