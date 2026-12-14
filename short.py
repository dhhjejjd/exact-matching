"""Exact Matching as marked cubic cycle packing. Python 3.10+, NetworkX 3.x.
A vertex of the cubic graph is expanded to a red path with ports 0,1,2.
The marked port is 0 (the middle). All inter-path edges are blue.
"""
from collections import Counter
from itertools import combinations
from random import Random
import networkx as nx


def reduce_graph(n,E):
    # E consists of triples u,v,red. Returns expanded graph, shift, decoder, cubic graph.
    assert n>=2 and n%2==0
    H = nx.Graph()
    G = nx.Graph()
    def node():
        i = len(H)
        H.add_node(i)
        G.add_edge(3*i,3*i+1,red=1)
        G.add_edge(3*i,3*i+2,red=1)
        return (3*i,3*i+1,3*i+2)
    def link(x,y):
        assert x//3!=y//3 and not H.has_edge(x//3,y//3)
        H.add_edge(x//3,y//3,ports=(x,y))
        G.add_edge(x,y,red=0)

    spare = []
    def chain(x,y,length):
        for _ in range(length):
            a,b,c = node()
            link(x,a)
            spare.append(c)
            x = b
        link(x,y)

    deg = Counter(v for u,w,_ in E for v in (u,w))
    assert all(deg[i] for i in range(n))
    roots,out = [],[]
    hsum = 0
    for v in range(n):
        h = max(1,(deg[v]-1).bit_length())
        hsum += h
        a,b,c = node()
        roots.append(a)
        row = [b,c]
        for _ in range(h-1):
            nxt = []
            for z in row:
                a,b,c = node()
                link(z,a)
                nxt.extend((b,c))
            row = nxt
        spare.extend(row[deg[v]:])
        out.append(row[:deg[v]])
    decode = []
    for u,v,r in E:
        x,y = out[u].pop(),out[v].pop()
        decode.append(x)
        chain(x,y,1+r)
    L = n//2+1
    for x,y in zip(roots[::2],roots[1::2]):
        chain(x,y,L)
    # One tree propagates forced use to all spare ports.
    while len(spare)>1:
        x,y = spare.pop(),spare.pop()
        a,b,c = node()
        link(b,x)
        link(c,y)
        spare.append(a)
    # K4 with edge 01 subdivided by 4. Parent pointers 4<-0,1 and 0<-2,3.
    ports = [list(node()) for _ in range(5)]
    link(spare.pop(),ports[4].pop(0))
    for j,i in ((0,4),(1,4),(2,0),(3,0)):
        link(ports[j].pop(0),ports[i].pop())
    for j,i in ((1,2),(1,3),(2,3)):
        link(ports[j].pop(),ports[i].pop())
    assert nx.is_connected(H) and all(d==3 for v,d in H.degree())
    assert len(list(nx.bridges(H)))==1
    assert all(sum(not G[v][w]['red'] for w in G[v])==1 for v in G)
    return G,hsum+(L+1)*(n//2),decode,H


def enumerate_pm(G):
    # Direct branching on expanded vertices. No gadget rules or target pruning.
    N = {v:set(G[v]) for v in G}
    def visit(S,R):
        while S:
            a = min(S,key=lambda v:(len(N[v]&S),-v))
            choices = N[a]&S
            if len(choices)!=1:
                for b in choices:
                    yield from visit(S-{a,b}, R | ({a,b} if G[a][b]['red'] else set()))
                return
            b = next(iter(choices))
            if G[a][b]['red']:
                R.update((a,b))
            S.difference_update((a,b))
        yield R
    yield from visit(set(G),set())


def audit():
    rng = Random(31)
    cases = 0
    for n in (2,4,6,8):
        for rep in range(6):
            E = [(a,b,rng.randrange(2)) for a,b in combinations(range(n),2)
                 if (rep!=0 and b==a+1 and a%2==0) or
                 (rep==0 and a==0) or rng.random()<.22]
            if rep==0:
                E = [(0,b,b%2) for b in range(1,n)]
            G,base,decode,H = reduce_graph(n,E)
            def raw(S):
                if not S:
                    yield frozenset()
                    return
                a = min(S)
                for i,(v,w,r) in enumerate(E):
                    if v==a and w in S:
                        for F in raw(S-{v,w}):
                            yield F|{i}
            goal = Counter((F,sum(E[i][2] for i in F)) for F in raw(set(range(n))))
            seen = Counter()
            for R in enumerate_pm(G):
                k = len(R)//2-base
                if k>=0:
                    F = frozenset(i for i,x in enumerate(decode) if x in R)
                    seen[F,k]+=1
            assert seen==goal
            cases+=1
    print(cases,'instances: cubic structure, one bridge, decoded witnesses and multiplicities OK')


if __name__=='__main__':
    audit()

