"""Live marked cubic reduction. Python 3.10+, NetworkX 3.x.
Place marked.py and short.py beside this file for the spectrum audit.
"""
from collections import Counter
from itertools import combinations
from random import Random
import networkx as nx


def build(n,E):
    """E maps unordered pairs (i,j), i<j, to red indicators.
    Return cubic graph, marked successor map, shift, original link map.
    """
    assert n>=4 and n%2==0
    H,f = nx.Graph(),{}
    def new():
        v = len(H)
        H.add_node(v)
        return v
    def link(a,b):
        assert a!=b and not H.has_edge(a,b)
        H.add_edge(a,b)
    def attach(p,c):
        link(p,c)
        assert c not in f
        f[c] = p

    h = (n-2).bit_length()
    m = n//2+2
    incoming = [[] for _ in range(n)]
    trees,ports = [],{}
    def spare(i,v,avoid):
        j = next(j for j in range(n) if j not in (i,avoid))
        incoming[j].append(v)
        return j
    for i in range(n):
        row = [new()]
        trees.append(row[0])
        for _ in range(h-1):
            children = []
            for v in row:
                for _ in range(2):
                    y = new()
                    attach(v,y)
                    children.append(y)
            row = children
        nbr = sorted(j for j in range(n) if (min(i,j),max(i,j)) in E)
        for k,v in enumerate(row):
            used = None
            for pos in (2*k,2*k+1):
                if pos>=len(nbr):
                    used = spare(i,v,used)
                else:
                    j = nbr[pos]
                    if i<j and E[i,j]:
                        y = new()
                        attach(v,y)
                        ports[i,j] = y
                        spare(i,y,j)
                    else:
                        ports[i,j] = v
                    used = j
    real = {}
    for a,b in E:
        x,y = ports[a,b],ports[b,a]
        link(x,y)
        real[tuple(sorted((x,y)))] = (a,b)
    stems = []
    for i in range(n):
        S = [new() for _ in range(n-1+len(incoming[i])+2*m)]
        stems.append(S)
        for a,b in zip(S,S[1:]+[trees[i]]):
            attach(a,b)
        for j,v in enumerate(incoming[i]):
            link(v,S[n-1+j])
    for i,S in enumerate(stems):
        if i<n//2:
            x,y = S[0],stems[i+n//2][0]
            link(x,y)
            f[x],f[y] = y,x
        for j in range(i+1,n):
            link(S[j-i-1],stems[j][n-(j-i)-1])
        for t in range(m):
            link(S[-2*m+t],stems[(i+1)%n][-m+t])
    assert all(H.degree(v)==3 and H.has_edge(v,f[v]) for v in H)
    return H,f,sum(len(S)+h for S in stems),real


def audit(n,E,connectivity):
    from marked import spectrum,edge
    H,f,D,real = build(n,E)
    if connectivity:
        assert nx.node_connectivity(H)==3
    roots = [v for v in H if f[f[v]]==v]
    assert len(roots)==n
    # Reconstruct trees and lengths independently from the successor map.
    depth,root = {},{}
    for v in H:
        u,d = v,1
        while u not in roots:
            d += 1
            u = f[u]
            assert d<=len(H)
        depth[v],root[v] = d,u
    weights = {}
    touched = set()
    for a,b in H.edges:
        if f[a]==b or f[b]==a:
            continue
        i,j = root[a],root[b]
        assert i!=j
        weights.setdefault(edge(i,j),[]).append(depth[a]+depth[b])
        # One positive link can be completed by a link on its two partners.
        for x in (a,b):
            while x not in roots:
                touched.add(edge(x,f[x]))
                x = f[x]
            touched.add(edge(x,f[x]))
        touched.add(edge(a,b))
    assert len(weights)==n*(n-1)//2
    assert touched=={edge(a,b) for a,b in H.edges}
    for v in roots:
        if v<f[v]:
            weights[edge(v,f[v])].append(0)

    def counts(V,W):
        if not V:
            return Counter({0:1})
        a = min(V)
        out = Counter()
        for b in V-{a}:
            if (a,b) in W:
                rest = counts(V-{a,b},W)
                for w in W[a,b]:
                    for k,t in rest.items():
                        out[w+k] += t
        return out
    full = counts(set(roots),weights)
    goal = counts(set(range(n)),{e:[r] for e,r in E.items()})
    assert {k-D:c for k,c in full.items() if k>=D}==goal
    witnesses = spectrum(H,f)
    assert set(witnesses)==set(full)
    for k,F in witnesses.items():
        if k>=D:
            chosen = [real[e] for e in F if e in real]
            assert sorted(v for e in chosen for v in e)==list(range(n))
            assert sum(E[e] for e in chosen)==k-D


if __name__=='__main__':
    rng = Random(912)
    for n in (4,6,8,10):
        for trial in range(8):
            E = {e:rng.randrange(2) for e in combinations(range(n),2)
                 if rng.random()<trial/7}
            audit(n,E,trial in (0,7))
    print('32 reductions checked including empty and complete graphs, 8 connectivity tests')

