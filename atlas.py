"""Alternating cycles and a residual modulus. Python 3.10+, NetworkX 3.x.
Simple loopless graphs. Edge 'w' is 0 or 1. Gain is relative to the minimum.
"""
from itertools import combinations
from random import Random
import networkx as nx


def edge(a,b):
    return min(a,b),max(a,b)


def cost(G,M):
    return sum(G[u][v]['w'] for u,v in M)


def opt(G,high=True):
    f = nx.max_weight_matching(G,maxcardinality=True,weight='w') if high else (
        nx.min_weight_matching(G,weight='w'))
    assert len(f)*2==len(G)
    return {edge(*e) for e in f}


def flips(G,A,B):
    D = nx.Graph()
    D.add_edges_from(A^B)
    for S in nx.connected_components(D):
        F = {edge(*e) for e in D.subgraph(S).edges}
        yield cost(G,F-A)-cost(G,F&A),F


def all_pm(G,S):
    if not S:
        yield set()
        return
    a = min(S)
    for b in set(G[a])&S:
        for M in all_pm(G,S-{a,b}):
            yield M|{edge(a,b)}


def escape(G,A,e):
    """A nonmultiple flip. Enumeration fallback on nonbipartite graphs."""
    if not nx.is_bipartite(G):
        for X in all_pm(G,set(G)):
            for w,F in flips(G,A,X):
                if w%e:
                    return w,F
        return None
    side = nx.bipartite.color(G)
    mate = {a:b for u,v in A for a,b in ((u,v),(v,u))}
    D = nx.DiGraph()
    for u,v in G.edges:
        if side[u]:
            u,v = v,u
        if mate[u]!=v:
            D.add_edge(u,mate[v],gain=G[u][v]['w']-G[v][mate[v]]['w'])
    for S in nx.strongly_connected_components(D):
        K = D.subgraph(S)
        s = next(iter(S))
        front = nx.single_source_shortest_path(K,s)
        back = nx.single_source_shortest_path(K.reverse(),s)
        walks = [front[u]+back[u][-2::-1] for u in S]
        walks += [front[u]+back[v][::-1] for u,v in K.edges]
        for P in walks:
            if sum(K[u][v]['gain'] for u,v in zip(P,P[1:]))%e==0:
                continue
            path = []
            for v in P:
                if v in path:
                    j = path.index(v)
                    Z = path[j:]+[v]
                    w = sum(K[x][y]['gain'] for x,y in zip(Z,Z[1:]))
                    if w%e:
                        F = {edge(x,mate[y]) for x,y in zip(Z,Z[1:])}
                        F |= {edge(y,mate[y]) for y in Z}
                        return w,F
                    path = path[:j]
                path.append(v)
            raise AssertionError()
    return None


def sums(weights):
    dp = {0:()}
    for i,w in enumerate(weights):
        for a in list(dp):
            dp.setdefault(a+w,dp[a]+(i,))
    return dp


def stabilize(R,d):
    return next(e for e in range(1,d+1) if d%e==0 and all((x+e)%d in R for x in R))


def seed(values,H,quick=True):
    # A quick test lets small inputs use the same certificate.
    for d in (range(H,0,-1) if quick else ()):
        I = [i for i,w in enumerate(values) if w%d==0][:101*H]
        D = sums([values[i] for i in I])
        if any(all(b+j*d in D for j in range(H+1)) for b in D):
            return I,d
    if len(values)<205*H:
        return None
    I = list(range(205*H))
    d = 1
    while True:
        r = H//d
        q = next((p for p in range(2,r+1) if
                  sum(values[i]%(p*d)!=0 for i in I)<102*r),None)
        if q is None:
            break
        d *= q
        I = [i for i in I if values[i]%d==0]
    J,I = I[:100*r],I[100*r:]
    D = sums([values[i]//d for i in J])
    p = next(p for p in range(1,r+1) if
             any(all(b+j*p in D for j in range(r+1)) for b in D))
    R = {0}
    while len(R)<p:
        i = next(i for i in I if values[i]//d%stabilize(R,p))
        I.remove(i)
        J.append(i)
        R |= {(x+values[i]//d)%p for x in R}
    return J+I[:H-r],d


def atlas(G,H):
    A,B = opt(G,False),opt(G)
    initial = [(w,F) for w,F in flips(G,A,B) if w>0]
    if any(w>H for w,F in initial):
        return 'large'
    pair = seed([w for w,F in initial],H)
    if pair is None:
        return 'short'
    I,d = pair
    # Retain only items needed by a progression, for smaller examples.
    D = sums([initial[i][0] for i in I])
    b = min(a for a in D if all(a+j*d in D for j in range(H+1)))
    used = {i for j in range(H+1) for i in D[b+j*d]}
    blocks = [initial[I[i]] for i in sorted(used)]
    U = set(G)
    for _,F in blocks:
        U -= {v for edge_ in F for v in edge_}
    R,T = {0},0
    while True:
        e = stabilize(R,d)
        sub = G.subgraph(U)
        base = {f for f in A if f[0] in U}
        item = escape(sub,base,e) if e>1 else None
        if item is None:
            break
        w,F = item
        if w>H:
            return 'large'
        blocks.append(item)
        T += w
        U -= {v for edge_ in F for v in edge_}
        R |= {(x+w)%d for x in R}
    tail = list(flips(sub,base,opt(sub)))
    if any(w>H for w,F in tail):
        return 'large'
    pool = blocks+tail
    V = sum(w for w,F in tail)
    D = sums([w for w,F in pool])
    witnesses = {}
    for k in range(b+T,b+H*d+V+1):
        if k%d in R:
            M = A.copy()
            for j in D[k]:
                M ^= pool[j][1]
            assert sorted(x for f in M for x in f)==sorted(G)
            assert cost(G,M)-cost(G,A)==k
            witnesses[k] = M
        else:
            assert k not in D
    return e,d,R,blocks,sub,base,witnesses


def audit():
    rng = Random(751)
    for H in range(2,7):
        for values in ([H]*(205*H),[1+i%H for i in range(205*H)]):
            I,d = seed(values,H,quick=False)
            assert len(I)==len(set(I))<=101*H and all(values[i]%d==0 for i in I)
            D = sums([values[i] for i in I])
            assert any(all(b+j*d in D for j in range(H+1)) for b in D)
    print('scaled seed checks OK')
    for n in (4,6,8,10):
        for rep in range(30):
            G = nx.Graph()
            for i,j in combinations(range(n),2):
                if (j==i+1 and i%2==0) or ((rep%2 or (i-j)%2) and rng.random()<.35):
                    G.add_edge(i,j,w=rng.randrange(2))
            A = opt(G,False)
            for d in (2,3,4,6):
                got = escape(G,A,d)
                truth = any((cost(G,X)-cost(G,A))%d for X in all_pm(G,set(G)))
                assert bool(got)==truth
                if got:
                    w,F = got
                    assert w%d and cost(G,A^F)==cost(G,A)+w
                    assert sorted(x for e in A^F for x in e)==list(range(n))
    print('480 modular oracle comparisons OK')
    for extras in ([],[2],[2,1]):
        G = nx.Graph()
        j = 0
        # Six gain-four cycles and optional smaller ones.
        for w in [4]*6+extras:
            n = max(2,w)
            for i in range(n):
                G.add_edge(j+i,j+n+i,w=0)
                G.add_edge(j+i,j+n+(i+1)%n,w=int(i<w))
            j += 2*n
        e,d,R,blocks,sub,A,Y = atlas(G,4)
        assert not any((cost(sub,X)-cost(sub,A))%e for X in all_pm(sub,set(sub)))
        assert d==4 and e==[4,2,1][len(extras)]
        assert R==set(range(0,4,e))
        print('extra gains',extras,'residual modulus',e,'certified',sorted(Y))
    # Every max cycle is needed in the seed. Each also has a gain-one
    # alternative sharing one label, invisible after the deletion.
    G = nx.Graph()
    for a in range(0,40,10):
        for i in range(5):
            G.add_edge(a+i,a+5+i,w=0)
        for i in range(4):
            G.add_edge(a+i,a+5+(i+1)%4,w=1)
        G.add_edge(a,a+9,w=1)
        G.add_edge(a+4,a+5,w=0)
    e,d,R,blocks,sub,A,Y = atlas(G,4)
    assert e==4 and 5 not in Y and any(cost(G,M)==5 for M in all_pm(G,set(G)))
    print('broken-block regression OK')


if __name__=='__main__':
    audit()

