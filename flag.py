"""Primitive inverse-block degrees without containment assumptions. See flag.md."""
from functools import lru_cache
from itertools import combinations
from random import Random
import networkx as nx
from divisor import arc_cost, parity, parallel, direct
from hankel import components
from pencil import certified_factor, pm
from tall import leading


def entry(G,i,j):
    V = set(G)
    if i==j:
        return (0,())
    parts = components(G,V-{i,j})
    if parts is None:
        return (0,())
    order = sorted(G)
    blocks = tuple(sorted(tuple(sorted(S)) for S in parts))
    sign = (-1)**(order.index(i)+order.index(j))*(1 if i<j else -1)
    return sign*parity(sum(blocks,())),blocks


def lines(G,U,i,j):
    for k in U:
        w = (entry(G,i,k),entry(G,j,k))
        if w[0][0] or w[1][0]:
            yield w


def sources(G,X,J,trace):
    V = frozenset(G)
    R,C = V-J,V-X
    parts = components(G,V)
    if parts is None or arc_cost(G,R,C,1,{}) is None:
        raise ValueError('perfect matching and independent columns required')
    @lru_cache(None)
    def rank(B,T):
        arcs = [(u,v) for u in B for v in G[u] if v in T]
        return certified_factor(G,arcs,[1]*len(arcs))
    # Complete compulsory columns to one fixed nonsingular minor.
    B = C
    for u in sorted(X):
        if rank(R,B|{u})>len(B):
            B = B|{u}
    assert len(B)==len(R)

    @lru_cache(None)
    def square(S):
        if not S<=R:
            return False
        arcs = [(u,v) for u in R for v in G[u]]
        b = len(V)+1
        gain = [b*(1+int(v in C))+int((u in S)!=(v in S)) for u,v in arcs]
        return certified_factor(G,arcs,gain)==b*(len(R)+len(C))

    def choose(i,j):
        S = next((s for s in parts if i in s and j in s),None)
        if S is None or not pm(G.subgraph(S-{i,j})):
            return 'F'
        ws = list(lines(G,J,i,j))
        if not ws:
            return 'M'
        if any(not parallel(ws[0],w) for w in ws[1:]):
            return 'F'
        if not {i,j}<=R:
            return 'P'
        D = R-{i,j}
        q = len(C)-rank(D,C)
        if not q:
            return 'P'
        if q==2:
            return 'M'
        L = frozenset(u for u in C if rank(D,C-{u})==len(C)-1)
        pair = frozenset((i,j))
        if not L&pair:
            return 'P'
        if not pair<=L:
            # One zero slope. Its equation must be identically zero.
            u = next(iter(pair&L))
            if rank(D|{u},C)==len(C):
                return 'P'
            trace.add('axis')
            return 'M' if not ws[0][int(u==i)][0] else 'P'
        K = L&D
        if rank(K|pair,L-pair)!=rank(K,L):
            return 'P'
        k = rank(K,L)
        dim = 2+rank(K,L-pair)-k
        T = frozenset()
        for u in sorted(K):
            if rank(T|{u},L)>len(T):
                T = T|{u}
        if dim==1:
            H = G.subgraph(L).copy()
            d = len(L)-2*len(nx.max_weight_matching(H,maxcardinality=True))
            for a in range(d):
                v = max(V)+1+a
                H.add_node(v)
                for u in L-T:
                    H.add_edge(u,v)
            assert pm(H)
            p = next(lines(H,set(H)-T,i,j))
            same = parallel(p,ws[0])
            trace.add(('line',same))
            return 'M' if same else 'P'
        assert dim==2
        T = T|pair
        assert rank(T,L)==len(T)
        for u in sorted(L-T):
            if rank(T|{u},L)>len(T):
                T = T|{u}
        same = S in components(G,T)
        twice = square(S) if same else False
        trace.add(('plane',same,twice))
        return 'M' if not same or twice else 'P'
    return B,{e:choose(*e) for e in sorted(tuple(sorted(e)) for e in G.edges)}


def primitive(G,X,J,shift=None,trace=None):
    V = frozenset(G)
    X,J = frozenset(X),frozenset(J)
    R,C = V-J,V-X
    B,src = sources(G,X,J,trace if trace is not None else set())
    total = 0
    for sign in (1,-1):
        cost = {e:sign*G.edges[e]['red'] for e in src}
        init = {}
        if 'M' in src.values():
            init['M'] = leading(G,R,B,cost)
        if 'F' in src.values():
            init['F'] = leading(G,R,C,cost)
        if 'P' in src.values():
            H = G.copy()
            for k,e in enumerate(src):
                H.edges[e]['score'] = -(cost[e]*3**len(src)+3**k)
            match = nx.max_weight_matching(H,maxcardinality=True,weight='score')
            M = {tuple(sorted(e)) for e in match}
            init['P'] = {e:int(e in M) for e in src}
        total += sum(cost[e]*init[src[e]][e] for e in src)
        total -= arc_cost(G,R,C,sign,shift or {})
    return total


def motion(G,X,J):
    R = set(G)-J
    B,_ = sources(G,frozenset(X),frozenset(J),set())
    I = set(G)-B
    a = arc_cost(G,R,B,1,{})
    H = nx.DiGraph()
    H.add_nodes_from(X)
    for i in I:
        for x in X-I:
            b = arc_cost(G,R,(B-{x})|{i},1,{})
            if b is not None:
                H.add_edge(i,x,d=b-a)
                H.add_edge(x,i,d=a-b)
    p = {}
    for i in H:
        if i not in p:
            p[i] = 0
            for u,v in nx.bfs_edges(H,i):
                p[v] = p[u]+H[u][v]['d']
    return p if primitive(G,X,J,shift=p)==0 else None


if __name__=='__main__':
    rng = Random(182)
    seen = set()
    total = 0
    def check(G,X,J):
        global total
        ref = direct(G,X,J)
        if ref is None:
            return
        got = primitive(G,X,J,trace=seen)
        assert ref[0]==got,(list(G.edges(data=True)),X,J,got,ref)
        if total%7==0:
            assert (motion(G,X,J) is not None)==ref[1]
        total += 1

    for n in (4,6,8):
        for _ in range(25):
            G = nx.Graph()
            for i,j in combinations(range(n),2):
                if i//2==j//2 or rng.randrange(5)==0:
                    G.add_edge(i,j,red=rng.randrange(2))
            for _ in range(2):
                X = {i for i in G if rng.randrange(3)}
                J = {i for i in G if rng.randrange(3)==0}
                check(G,X,J)
    for i in range(4):
        for j in range(4):
            G = nx.cycle_graph(4)
            G.add_edges_from([(4,5),(i,4)])
            for e in G.edges:
                G.edges[e]['red'] = int(e in {(0,1),(2,3)})
            check(G,{4,5,j},{4,5})
            check(G,{5,j},{4})
    for links in [[(0,4)],[(0,4),(1,4)]]:
        G = nx.complete_graph(4)
        G.add_edges_from([(4,5)]+links)
        for e in G.edges:
            G.edges[e]['red'] = int(e in {(0,1),(2,3)})
        check(G,{4,5},{5})
        for j in range(4):
            check(G,{4,5,j},{4,5})
    G = nx.complete_graph(4)
    G.add_edges_from([(4,5),(6,7),(0,4),(1,4),(2,6),(3,6)])
    for e in G.edges:
        G.edges[e]['red'] = int(e in {(0,1),(2,3)})
    check(G,{4,7},{5})
    print('primitive degree checks',total,'branches',seen)

