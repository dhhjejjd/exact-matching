"""Small-instance audit of symmetric.md. Requires turns.py and NetworkX 3.x."""
from itertools import combinations
from collections import Counter
from random import Random
import networkx as nx
from turns import direct, label, lap_matching, odd_lap, pins

stats = Counter()


def bags(G):
    if len(G)<=3:
        yield set(G)
        return
    for size in range(3):
        for S in combinations(sorted(G),size):
            parts = list(nx.connected_components(G.subgraph(set(G)-set(S))))
            if len(parts)<2:
                continue
            for W in parts:
                child = G.subgraph(W|set(S)).copy()
                if size==2:
                    child.add_edge(*S)
                yield from bags(child)
            return
    yield set(G)


def project(H,h):
    K = nx.Graph()
    b = len(H)-h
    K.add_nodes_from(label(i,b) for i in H)
    for i,j in H.edges:
        u,v = label(i,b),label(j,b)
        if u==v:
            continue
        bit = 1 ^ (i%2 if i<b else 0) ^ (j%2 if j<b else 0)
        if not K.has_edge(u,v):
            K.add_edge(u,v,bits=set())
        K[u][v]['bits'].add(bit)
    return K


def torso(K,B):
    T = nx.Graph()
    T.add_nodes_from(B)
    for W in nx.connected_components(K.subgraph(set(K)-B)):
        assert len(nx.node_boundary(K,W))<=2
    for u,v in combinations(sorted(B),2):
        opts = set()
        for path in nx.all_simple_paths(K.subgraph((set(K)-B)|{u,v}),u,v):
            vals = {0}
            for i,j in zip(path,path[1:]):
                vals = {a^b for a in vals for b in K[i][j]['bits']}
            opts.update(vals)
        if opts:
            T.add_edge(u,v,bits=opts)
    assert len(B)<=3 or nx.node_connectivity(T)>=3
    return T


def balanced(T,X):
    p = {}
    for s in set(T)-X:
        if s in p:
            continue
        p[s] = 0
        todo = [s]
        while todo:
            u = todo.pop()
            for v in set(T[u])-X:
                for a in T[u][v]['bits']:
                    want = p[u]^a
                    if v in p and p[v]!=want:
                        return False
                    if v not in p:
                        p[v] = want
                        todo.append(v)
    return True


def deletion(T):
    D = nx.Graph()
    D.add_edges_from((u,v) for u,v in T.edges if len(T[u][v]['bits'])==2)
    M = nx.max_weight_matching(D,maxcardinality=True)
    assert len(M)<=3
    if M:
        stats['ambiguous']+=1
    for k in range(len(T)+1):
        for S in combinations(sorted(T),k):
            if balanced(T,set(S)):
                return set(S)


def audit(H,h):
    P = direct(H,h) if len(H)<=8 else large_direct(H,h)
    if P is None:
        return
    C = odd_lap(H)
    if not C:
        return
    b = len(H)-h
    Y = lap_matching(len(H),C)
    y = P[Y]
    assert y==max(w for w in P.values() if (len(H)-w)%2)
    # Find positive single flips directly on assignment permutations.
    inv = {v:i for i,v in enumerate(Y)}
    supports = []
    higher = []
    for M,w in P.items():
        if w<=y:
            continue
        higher.append(M)
        R = {i for i,j in enumerate(M) if j!=Y[i]}
        i = min(R)
        seen = set()
        while i not in seen:
            seen.add(i)
            i = inv[M[i]]
        if seen==R:
            supports.append({label(z,b) for j in R for z in (j,Y[j])})
    K = project(H,h)
    central = 0
    for B in bags(K):
        T = torso(K,B)
        if any(not S&B for S in supports):
            continue
        central += 1
        if len(B)>=4:
            stats["large_torso"]+=1
        L = [label(i,b) for i in C if label(i,b) in B]
        L = list(dict.fromkeys(L))
        if len(L)<2:
            W = nx.node_connected_component(K.subgraph(set(K)-B),
                                           next(label(i,b) for i in C if label(i,b) not in B))
            X = set(nx.node_boundary(K,W))
            stats['short']+=1
        else:
            X = deletion(T)
            ext = {v for i,u in enumerate(L) if u in X
                   for v in (L[i-1],L[(i+1)%len(L)])}
            if ext-X:
                stats['extended']+=1
            X |= ext
        F = pins(Y,X,h)
        assert all(any(M[i]!=j for i,j in F) for M in higher)
        stats['bags']+=1
    assert central
    stats['graphs']+=1


def large_direct(H,h):
    # Independent enumeration with prefix pruning by allowed columns.
    P = {}
    n = len(H)
    def visit(p,free):
        i = len(p)
        if not free:
            P[p] = sum(u==v for u,v in enumerate(p))
            left = set(H)
            while left:
                v = min(left)
                gain = 0
                while v in left:
                    left.remove(v)
                    gain += (p[v]==v)-(v>=n-h)
                    v = p[v]^1 if p[v]<n-h else p[v]
                assert 0<=gain<=2
            return
        for j in free & (set(H[i])|{i}):
            visit(p+(j,),free-{j})
    visit((),set(H))
    return P


def full_example():
    # K3,3 plus a special edge and its parallel virtual alternative.
    H = nx.Graph([(0,1),(2,3),(4,5),(0,2),(0,9),(2,9)])
    H.add_edges_from((i,j) for i in (0,2,4) for j in (6,7,8))
    audit(H,4)


def virtual_example():
    # Clique with private mates. A single extra
    # two-edge path via a fixed label gives an ambiguous torso edge.
    H = nx.Graph([(2*i,2*i+1) for i in range(5)])
    for i,j in combinations(range(5),2):
        H.add_edge(2*i,2*j)
    H.add_edges_from([(0,10),(10,2)])
    # This dense clique is only a test of path labels, not the gain promise.
    K = project(H,1)
    T = torso(K,set(range(5)))
    assert T[0][1]['bits']=={0,1}


if __name__=='__main__':
    base = [(0,1),(2,3),(4,5)]
    E = sorted(set(combinations(range(6),2))-set(base))
    for mask in range(1<<len(E)):
        H = nx.Graph(base)
        H.add_edges_from(e for i,e in enumerate(E) if mask>>i&1)
        audit(H,0)
    rng = Random(283)
    for n,h in ((7,1),(8,2),(8,0)):
        for _ in range(120):
            H = nx.Graph()
            H.add_nodes_from(range(n))
            H.add_edges_from((i,i+1) for i in range(0,n-h,2))
            H.add_edges_from(e for e in combinations(range(n),2) if rng.random()<0.19)
            audit(H,h)
    full_example()
    virtual_example()
    print(dict(stats))

