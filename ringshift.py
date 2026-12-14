"""Marked cubic expander reduction. Python 3.10+, NetworkX.
Port 0 is marked. Directed ring marks point to the successor.
"""
from math import isqrt
from collections import Counter
from itertools import combinations
from random import Random
import networkx as nx


def reduce_graph(n,E,k):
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
    heights = []
    for v in range(n):
        h = max(2,(deg[v]-1).bit_length())
        heights.append(h)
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
        chain(x,y,2+r)
    r = n//2
    assert 0<=k<=r and len(E)<=n*(n-1)//2
    M = n+2*max(heights)+4
    D = r*M
    for i in range(0,n,2):
        chain(roots[i],roots[i+1],M-2-heights[i]-heights[i+1])
    pad = (r+1-len(H)+D+2*k)%M
    for _ in range(pad):
        a,b,c = node()
        link(spare.pop(),b)
        spare.extend([c,a])
    C = len(H)
    delta = 2*(D+k)-C
    assert (len(spare)-delta)%2==0
    s = (len(spare)-delta)//2
    assert min(s,len(spare)-s)>=r
    comp = {x:i for i,S in enumerate(nx.connected_components(H)) for x in S}
    pools = [[] for _ in range(2)]
    left = []
    count = Counter()
    for x in spare:
        i = comp[x//3]
        if count[i]<2:
            pools[count[i]].append(x)
        else:
            left.append(x)
        count[i] += 1
    assert min(count.values())>=2
    cut = s-len(pools[0])
    pools[0] += left[:cut]
    pools[1] += left[cut:]
    q = isqrt(C-1)+1
    if (D+k+5*q*q+s)%2:
        q += 1
    rings = []
    for pool in pools:
        ring = []
        for i in range(q*q):
            row = [node() for _ in range(5)]
            for x in pool[i::q*q]:
                z = node()
                link(x,z[2])
                row.append(z)
            ring.append(row)
        flat = [z for row in ring for z in row]
        for u,v in zip(flat,flat[1:]+flat[:1]):
            link(u[0],v[1])
        rings.append(ring)
    for i,row in enumerate(rings[0]):
        x,y = divmod(i,q)
        for j,(a,b) in enumerate([(x,y),(x+2*y,y),(x+2*y+1,y),
                                   (x,y+2*x),(x,y+2*x+1)]):
            link(row[j][2],rings[1][(a%q)*q+b%q][j][2])
    assert all(d==3 for v,d in H.degree())
    assert all(sum(not G[v][w]['red'] for w in G[v])==1 for v in G)
    assert 2*(D+5*q*q+s+k)==len(H)
    assert len(H)%4==0
    return G,len(H)//2-k,decode,H


def solutions(H):
    # Branch on edge bits, propagating only the local truth table.
    triples = []
    for v in H:
        ports = {}
        for w in H[v]:
            a,b = H[v][w]['ports']
            ports[(a if a//3==v else b)%3] = min(a,b)
        triples.append(tuple(ports[i] for i in range(3)))
    incident = {}
    for row in triples:
        for e in row:
            incident.setdefault(e,[]).append(row)
    table = [(0,0,0),(1,1,0),(1,0,1)]
    def go(bits,queue):
        while queue:
            row = queue.pop()
            ok = [z for z in table if all(bits.get(e,j)==j for e,j in zip(row,z))]
            if not ok:
                return
            for e,vals in zip(row,zip(*ok)):
                if e not in bits and len(set(vals))==1:
                    bits[e] = vals[0]
                    queue.extend(incident[e])
        if len(bits)==len(incident):
            yield bits
            return
        e = next(e for e in reversed(incident) if e not in bits)
        for j in (0,1):
            yield from go(bits|{e:j},incident[e][:])
    yield from go({},triples[:])


def audit():
    rng = Random(37)
    cases = 0
    for n in (2,4,6,8):
        for rep in range(4):
            E = [(a,b,rng.randrange(2)) for a,b in combinations(range(n),2)
                 if (rep==0 and a==0) or (rep!=0 and
                    ((a%2==0 and b==a+1) or rng.random()<.16*rep))]
            k = rep%(n//2+1)
            G,base,decode,H = reduce_graph(n,E,k)
            if n<=4:
                assert all(nx.is_biconnected(H.subgraph(set(H)-{x})) for x in H)
            def raw(S):
                if not S:
                    yield frozenset()
                    return
                a = min(S)
                for i,(v,w,r) in enumerate(E):
                    if v==a and w in S:
                        for Z in raw(S-{v,w}):
                            yield Z|{i}
            expected = Counter((Z,sum(E[i][2] for i in Z)) for Z in raw(set(range(n))))
            seen = Counter()
            port = {x:min(e['ports']) for _,_,e in H.edges(data=True) for x in e['ports']}
            for bits in solutions(H):
                j = sum(bits.values())-base
                if 0<=j<=n//2:
                    seen[frozenset(i for i,x in enumerate(decode) if bits[port[x]]),j] += 1
            assert seen==expected
            cases += 1
    print(cases,'all shifted counts and decoded multiplicities passed')


if __name__=='__main__':
    audit()

