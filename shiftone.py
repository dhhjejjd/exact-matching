"""Shifted degree one. Tiny-instance shift search, see shiftone.md."""
from itertools import combinations
from random import Random
import networkx as nx
from divisor import arc_cost
from flag import primitive
from pencil import symbolic, pm


def profile(G,X,J):
    V = set(G)
    R = V-J
    values = {}
    for subset in combinations(sorted(X),len(J)):
        S = frozenset(subset)
        a = arc_cost(G,R,V-S,1,{})
        if a is not None:
            values[S] = (a,-arc_cost(G,R,V-S,-1,{}))
    return values


def best(G,X,J):
    # Enumerate only for small verification. The theorem uses valuated
    # matroid intersection in place of this enumeration.
    w = profile(G,X,J)
    if not w:
        raise ValueError('column basis required')
    I = max(w,key=lambda S:w[S][1]-w[S][0])
    a,b = w[I]
    H = nx.DiGraph()
    H.add_nodes_from(X)
    for i in I:
        for x in X-I:
            U = I-{i}|{x}
            if U in w:
                c,d = w[U]
                H.add_edge(i,x,weight=c-a)
                H.add_edge(x,i,weight=b-d)
    root = object()
    for x in X:
        H.add_edge(root,x,weight=0)
    p = nx.single_source_bellman_ford_path_length(H,root)
    del p[root]
    adj = {S:(c-sum(p[i] for i in S),d-sum(p[i] for i in S))
           for S,(c,d) in w.items()}
    assert min(t[0] for t in adj.values())==adj[I][0]
    assert max(t[1] for t in adj.values())==adj[I][1]
    return p,adj


def dual(G,X,J):
    assert J<=X
    V = set(G)
    H = G.copy()
    leaf = {x:max(V)+1+i for i,x in enumerate(sorted(X))}
    for x,u in leaf.items():
        H.add_edge(x,u,red=0)
    inputs = {leaf[x] for x in X-J}
    d = len(H)-2*len(nx.max_weight_matching(H,maxcardinality=True))
    dummy = set(range(max(H)+1,max(H)+1+d))
    H.add_nodes_from(dummy)
    for u in dummy:
        for v in inputs:
            H.add_edge(u,v,red=0)
    assert pm(H)
    return H,leaf,inputs|dummy


def sweep(G,S,Y,p):
    # Any projection of a degree-one plane has degree at most one.
    V = set(G)
    J = set()
    for y in sorted(Y):
        if arc_cost(G,V-(J|{y}),V-S,1,{}) is not None:
            J.add(y)
    if not J or len(J)==len(S):
        return len(J)
    d = primitive(G,S,J,shift=p)
    assert d in (0,1)
    return len(J)+d


def chain(profiles):
    # Entries: level, span dimension, core dimension, ranks at zero/infinity.
    graph = nx.Graph()
    total = 0
    for j,h,c,a,b in profiles:
        total += c
        assert c<=a<=c+1 and c<=b<=c+1 and max(a,b)<=h<=a+b-c
        if h==c:
            continue
        if h==c+1 and a==b==h:
            graph.add_edge(j,j+1)
        else:
            for k,r in [(j,a),(j+1,b)]:
                if r>c:
                    graph.add_node(k,pin=True)
    return total+sum(len(S)-1+int(any(graph.nodes[k].get('pin') for k in S))
                     for S in nx.connected_components(graph))


def solve(G,X,J,p,adj,subset=None):
    H,leaf,Y = dual(G,X,J)
    Q = {leaf[x]:-p[x] for x in X}
    profiles = []
    lo = min(a for a,b in adj.values())
    hi = max(b for a,b in adj.values())
    for j in set(p.values()):
        S = {i for i in X if p[i]==j}
        if subset is not None:
            S &= subset
        if not S:
            continue
        a = max(len(S&I) for I,t in adj.items() if t[0]==lo)
        b = max(len(S&I) for I,t in adj.items() if t[1]==hi)
        h = sweep(G,S,J,p)
        if min(a,b)<h or not h:
            c = a+b-h
        else:
            c = len(S)-(len(X)-len(J)+1)+sweep(H,{leaf[x] for x in X-S},Y,Q)
        profiles.append((j,h,c,a,b))
    return chain(profiles)


if __name__=='__main__':
    assert chain([(0,1,0,0,1),(1,1,0,1,1),(2,1,0,1,0)])==2
    assert chain([(0,1,0,0,1),(1,1,1,1,1),(2,1,0,1,0)])==3
    rng = Random(23)
    cases = 0
    for trial in range(80):
        G = nx.cycle_graph(6)
        G.add_edges_from(rng.sample(list(nx.non_edges(G)),3))
        for e in G.edges:
            G.edges[e]['red'] = rng.randrange(2)
        X = set(rng.sample(range(6),rng.randrange(3,7)))
        J = set(rng.sample(sorted(X),rng.randrange(1,3)))
        if arc_cost(G,set(G)-J,set(G)-X,1,{}) is None:
            continue
        p,w = best(G,X,J)
        if primitive(G,X,J,shift=p)!=1:
            continue
        for S in (X,X-{min(X)}):
            got = solve(G,X,J,p,w,S)
            ref = symbolic(G,J,set(G)-S)
            assert got==ref,(list(G.edges(data=True)),X,J,p,S,got,ref)
        cases += 1
        if cases==8:
            break
    print('degree-one instances',cases)
    assert cases
    G = nx.Graph()
    for s in '01 05 02 04 12 13 23 24 34 45'.split():
        G.add_edge(*map(int,s),red=int(s not in {'05','13','45'}))
    X,J = {1,3,4,5},{1,5}
    p,w = best(G,X,J)
    assert primitive(G,X,J)==2 and primitive(G,X,J,shift=p)==1
    assert solve(G,X,J,p,w)==symbolic(G,J,set(G)-X)==4
    print('degree drop',p)

