"""Marked cubic packing via mutual pairs. NetworkX 3.x, Python 3.10+.
H is a simple cubic graph on consecutive integers. f[v] is the marked neighbor.
Returns one packing (a set of edges) per possible vertex count.
"""
from collections import defaultdict
from random import Random
import networkx as nx
from short import reduce_graph,enumerate_pm


def edge(a,b):
    return min(a,b),max(a,b)


def spectrum(H,f):
    pairs = [v for v in H if v<f[v] and f[f[v]]==v]
    roots = [x for v in pairs for x in (v,f[v])]
    ids = {v:i for i,v in enumerate(roots)}
    paths,cycles = {},{}
    for v in H:
        P = []
        w = v
        while w not in ids and w not in P:
            P.append(w)
            w = f[w]
        if w in ids:
            paths[v] = ids[w],frozenset(edge(x,f[x]) for x in P)
        else:
            C = frozenset(edge(x,f[x]) for x in P[P.index(w):])
            cycles[C] = len(C)
    links = defaultdict(list)
    for i in range(len(pairs)):
        links[2*i,2*i+1].append((0,frozenset()))
    for u,v in H.edges:
        if f[u]==v or f[v]==u or u not in paths or v not in paths:
            continue
        a,A = paths[u]
        b,B = paths[v]
        if a!=b:
            P = A|B|{edge(u,v)}
            links[edge(a,b)].append((len(P)+1,P))

    # On activating a pair, include its middle link in the witness.
    # Count vertices only on adding a link between two endpoint trees.
    dp = [dict() for _ in range(1<<len(pairs))]
    dp[0][-1,-1,0] = frozenset()
    for mask,D in enumerate(dp):
        for (a,b,c),F in list(D.items()):
            if a<0:
                continue
            for w,P in links.get(edge(a,b),()):
                if w:
                    D[-1,-1,c+w] = F|P
        for i,v in enumerate(pairs):
            if (mask>>i)&1:
                continue
            T = dp[mask|(1<<i)]
            j = 2*i
            middle = {edge(v,f[v])}
            for (a,b,c),F in D.items():
                if a<0:
                    T[-1,-1,c] = F   # zero option
                    T[j,j+1,c] = F|middle
                else:
                    for t in (j,j+1):
                        for w,P in links.get(edge(b,t),()):
                            assert w>0
                            T[a,t^1,c+w] = F|P|middle
    ans = {c:F for (a,b,c),F in dp[-1].items() if a<0}
    for C,w in cycles.items():
        for c,F in list(ans.items()):
            ans[c+w] = F|C
    for k,F in ans.items():
        assert len(F)==k
        for v in H:
            used = {u for u in H[v] if edge(v,u) in F}
            assert not used or (len(used)==2 and f[v] in used)
    return ans


def audit():
    rng = Random(471)
    for n in (4,6,8,10):
        for rep in range(10):
            H = nx.random_regular_graph(3,n,seed=rng)
            f = {v:rng.choice(list(H[v])) for v in H}
            G = nx.Graph()
            ports = {}
            for v in H:
                other = sorted(set(H[v])-{f[v]})
                for i,u in enumerate([f[v]]+other):
                    ports[v,u] = 3*v+i
                    if i:
                        G.add_edge(3*v,3*v+i,red=1)
            for a,b in H.edges:
                G.add_edge(ports[a,b],ports[b,a],red=0)
            assert set(spectrum(H,f))=={len(R)//2 for R in enumerate_pm(G)}
    for n in (4,6,8):
        E = [(v,w,rng.randrange(2)) for v in range(n) for w in range(v+1,n)]
        G,base,decode,H = reduce_graph(n,E)
        f = {}
        for u,v,row in H.edges(data=True):
            a,b = row['ports']
            if a%3==0:
                f[a//3] = b//3
            if b%3==0:
                f[b//3] = a//3
        assert sum(f[f[v]]==v for v in H)==n+2
        assert set(spectrum(H,f))=={len(R)//2 for R in enumerate_pm(G)}
    print('40 random cubic graphs and 3 reductions: all spectra and witnesses OK')


if __name__=='__main__':
    from short import audit as check_reduction
    check_reduction()
    audit()

