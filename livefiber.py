"""Construction and finite checks for livefiber.md. Python 3.10+, NetworkX.
Input graph simple, vertices 0..2n-1, edge attribute red in {0,1}.
"""
from itertools import combinations
import networkx as nx


def compile_graph(F,k,r):
    n = len(F)//2
    assert n and r>=1 and sorted(F)==list(range(2*n))
    b = max(n,r)
    D = 3*b+1
    def pm(J):
        return 2*len(nx.max_weight_matching(J,maxcardinality=True))==len(J)
    def no():
        H = nx.cycle_graph(4)
        nx.set_edge_attributes(H,0,'red')
        return H,1,None
    if not pm(F):
        return no()
    G = nx.create_empty_copy(F)
    for i,j in F.edges:
        if pm(F.subgraph(set(F)-{i,j})):
            G.add_edge(i,j,red=F[i][j]['red'])
    for sign in [-1,1]:
        for i,j in G.edges:
            G[i][j]['cost'] = sign*G[i][j]['red']
        M = nx.max_weight_matching(G,maxcardinality=True,weight='cost')
        if sign*k>sign*sum(G.edges[e]['red'] for e in M):
            return no()
    colors = [{G[i][j]['red'] for j in G[i]} for i in G]
    C = colors.count({1})
    K = (2*k-C)*sum(D**i for i in range(r+1))+2*r*b*D**r
    E = []
    def add(u,v,w=0,label=None):
        E.append((u,v,w,label))
    for i in range(r+1):
        def port(j,c):
            return (i,j,c if len(colors[j])==2 else 0)
        for j in G:
            if len(colors[j])==2:
                add(port(j,0),(i,j,2),D**i)
                add(port(j,1),(i,j,2))
        for u,v in G.edges:
            c = G[u][v]['red']
            add(port(u,c),port(v,c),0,(i,u,v))
    entrances = {}
    for h in range(r):
        start,end = ('s',h),('t',h)
        entrances[start] = len(E)
        for i in range(r+1):
            V = [start]+[('b',h,i,j) for j in range(4*b)]+[end]
            for j,(u,v) in enumerate(zip(V,V[1:])):
                add(u,v,0 if j else 2*b*(D**r-D**i))
                if j and not j%2:
                    add(u,v,2*D**i)
    p,q = 'p','q'
    J = nx.Graph()
    J.add_edges_from((u,v) for u,v,_,_ in E)
    add(p,q)
    for S in nx.connected_components(J):
        a = next((entrances[u] for u in S if u in entrances),None)
        if a is None:
            a = next(j for j,e in enumerate(E) if e[0] in S)
        u,v,w,label = E[a]
        add(p,u,w,label)
        add(q,v)
    # Distinct private paths also disambiguate the parallel choices.
    W = nx.Graph()
    for i,(u,v,w,label) in enumerate(E):
        path = [u]+[('inner',i,j) for j in range(2*w+2)]+[v]
        for j,(a,c) in enumerate(zip(path,path[1:])):
            W.add_edge(a,c,red=int(j<2*w and j%2==0),label=label if not j else None)
    H = nx.Graph()
    ports = {}
    for u in W:
        path = list(range(len(H),len(H)+2*W.degree(u)-1))
        nx.add_path(H,path,red=0)
        for j,v in enumerate(W[u]):
            ports[u,v] = path[2*j]
    for u,v,d in W.edges(data=True):
        H.add_edge(ports[u,v],ports[v,u],**d)
    def decode(M):
        copies = [set() for _ in range(r+1)]
        for e in M:
            t = H.edges[e].get('label')
            if t is not None:
                i,u,v = t
                copies[i].add((u,v))
        for B in copies:
            if len(B)==n and sum(G.edges[e]['red'] for e in B)==k:
                return B
        raise ValueError('not a target matching')
    return H,K,decode


def enumerate_pm(G):
    # No knowledge of the graph construction. Propagate forced edges.
    def visit(V,F):
        stack = list(V)
        while True:
            while stack:
                i = stack.pop()
                if i in V:
                    S = V.intersection(G[i])
                    if not S:
                        return
                    if len(S)==1:
                        j, = S
                        F.append((i,j))
                        V.difference_update((i,j))
                        stack.extend(G[i])
                        stack.extend(G[j])
            if not V:
                yield F
                return
            i = min(V)
            for j in V.intersection(G[i]):
                yield from visit(V-{i,j},F+[(i,j)])
            return
    return visit(set(G),[])


def verify(F,k,r):
    H,K,decode = compile_graph(F,k,r)
    assert nx.is_connected(H) and max(dict(H.degree()).values())<=3
    if nx.is_bipartite(F):
        assert nx.is_bipartite(H)
    reds = [e for e in H.edges if H.edges[e]['red']]
    ends = {v for e in reds for v in e}
    assert len(ends)==2*len(reds) and H.subgraph(ends).size()==len(reds)
    yes = any(sum(F.edges[e]['red'] for e in M)==k for M in enumerate_pm(F))
    ids = {frozenset(e):j for j,e in enumerate(H.edges)}
    patterns = [0]*len(ids)
    hit = total = 0
    for M in enumerate_pm(H):
        bit = 1<<total
        total += 1
        for e in M:
            patterns[ids[frozenset(e)]] |= bit
        if sum(H.edges[e]['red'] for e in M)==K:
            hit |= bit
            B = decode(M)
            assert {v for e in B for v in e}==set(F)
            assert len(B)*2==len(F) and sum(F.edges[e]['red'] for e in B)==k
    assert bool(hit)==yes and all(patterns)
    if yes:
        full = (1<<total)-1
        pool = set(patterns)|{full^p for p in patterns}
        for size in range(1,r+1):
            for L in combinations(pool,size):
                mask = full
                for x in L:
                    mask &= x
                assert not mask or mask & hit
    print('pins, vertices, all PM, target PM',r,len(H),total,hit.bit_count())


def carry():
    # Cheapest cost in correction tokens, conditional on every copy wrong.
    for n in range(1,9):
        for r in range(1,9):
            b = max(n,r)
            D = 3*b+1
            dp = {0:0}
            for _ in range(r+1):
                nxt = {}
                for h,c in dp.items():
                    for a in range(-n,n+1):
                        if not a:
                            continue
                        for j in range(-r,r+1):
                            t = c+(abs(D*j-h-a)+b-1)//b
                            if t<=r:
                                nxt[j] = min(t,nxt.get(j,r+1))
                dp = nxt
            assert 0 not in dp
    print('64 no-instance carry checks')


if __name__=='__main__':
    carry()
    for G,R,k,r in [(nx.path_graph(2),[(0,1)],1,2),
                     (nx.cycle_graph(4),[(0,1),(2,3)],1,1),
                     (nx.complete_graph(4),[(0,1)],1,1),
                     (nx.cycle_graph(4),[(0,1),(2,3)],2,1)]:
        nx.set_edge_attributes(G,0,'red')
        for e in R:
            G.edges[e]['red'] = 1
        verify(G,k,r)
