"""Finite checks for modular forcing on tree partitions. Python 3, NetworkX."""
from itertools import combinations, permutations, product
from random import Random
import networkx as nx


def matchings(V, w):
    if not V:
        yield frozenset()
        return
    i = min(V)
    for j in V-{i}:
        if (i,j) in w:
            for M in matchings(V-{i,j}, w):
                yield M|{(i,j)}


def verify(T, bags, w, q, directed=False):
    # Each vertex is a distinct integer. For the split-DAG test the row
    # vertices precede all columns and T is a path of consecutive indices.
    V = set().union(*bags)
    P = {M:sum(w[e] for e in M) for M in matchings(V,w)}
    assert P and nx.is_tree(T)
    root = 0
    depth = nx.single_source_shortest_path_length(T,root)
    order = sorted(T,key=depth.get,reverse=True)
    cuts = {}
    for i,j in T.edges:
        H = T.copy()
        H.remove_edge(i,j)
        S = set().union(*(bags[h] for h in nx.node_connected_component(H,i)))
        X = {e for e in w if len(S.intersection(e))==1}
        cover = None
        if not directed:
            G = nx.Graph()
            G.add_nodes_from(V)
            G.add_edges_from(X)
            M = nx.bipartite.maximum_matching(G,top_nodes=S)
            cover = nx.bipartite.to_vertex_cover(G,M,top_nodes=S)
        cuts[i,j] = X,cover
    count = 0
    for Y,y in P.items():
        if any(x>y and (x-y)%q==0 for x in P.values()):
            continue
        # Process deepest first, checking every reoptimization by enumeration.
        pivots = set()
        for v in order:
            H = T.subgraph([i for i in T if depth[i]>=depth[v] and i not in pivots])
            U = set().union(*(bags[i] for i in nx.node_connected_component(H,v)))
            if any(x>y and all(set(e)<=U for e in Y^M) for M,x in P.items()):
                pivots.add(v)
        assert len(pivots)<q
        F = set()
        for (i,j),(X,C) in cuts.items():
            if i not in pivots and j not in pivots:
                continue
            if directed:
                assert len(Y&X)==directed
                F.update(Y&X)
            else:
                F.update(e for e in Y if C.intersection(e))
        assert max(x for M,x in P.items() if M>=F)==y
        count += 1
    return count


def test_trees(rng):
    total = 0
    for _ in range(90):
        T = nx.Graph([(i,rng.randrange(i)) for i in range(1,6)])
        bags = [{2*i,2*i+1} for i in T]
        w = {e:rng.randrange(-3,5) for e in combinations(range(12),2)
             if e[0]//2==e[1]//2 or rng.random()<0.32}
        for q in (2,3,4):
            total += verify(T,bags,w,q)
    print('tree optima',total)


def test_split(rng):
    total = 0
    for _ in range(120):
        n = 7
        k = rng.choice((1,2))
        q = rng.choice((2,3,4))
        # Split labels 0..k-1. Remaining blocks have modular potentials.
        b = [0]*k+[1,1,2,2]+[3]*(n-k-4)
        p = [rng.randrange(q) for i in b]
        bags = [set(range(k)),set(),set(),set(),set(range(n,n+k))]
        for i in range(k,n):
            bags[b[i]].update((i,i+n))
        w = {}
        for i,j in product(range(n),repeat=2):
            if i==j:
                w[i,n+j] = 0
            elif (j<k or b[i]<=b[j]) and rng.random()<0.55:
                w[i,n+j] = (p[i]-p[j]+q*rng.randrange(-1,2)
                            if b[i]==b[j]>0 else rng.randrange(-4,5))
        total += verify(nx.path_graph(5),bags,w,q,k)
    print('split optima',total)


def sharp():
    # Every single edge is in a permutation with at least one fixed point.
    P = list(permutations(range(3)))
    score = lambda p:sum(i==j for i,j in enumerate(p))
    for p in P:
        if score(p)==0:
            for i in range(3):
                assert max(score(r) for r in P if r[i]==p[i])==1
            assert max(score(r) for r in P if r[:2]==p[:2])==0
    # q-1 independent unit improvements really can be needed.
    for q in range(2,9):
        assert max(i for i in range(q) if i%q==0)==0
        for t in range(q-1):
            assert max(sum(x) for x in product((0,1),repeat=q-1) if not any(x[:t]))>0
    print('sharpness examples OK')


if __name__=='__main__':
    r = Random(6934)
    test_trees(r)
    test_split(r)
    sharp()
