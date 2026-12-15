"""Static rank of one-source DAG transfers. Python 3.10+, NetworkX."""
from collections import Counter
from functools import lru_cache
from random import Random
import networkx as nx


def prepare(G,s,targets):
    # Private terminal copies also allow observed internal nodes.
    H = G.copy()
    ends = set()
    for v in targets:
        t = object()
        ends.add(t)
        H.add_edge(v,t,d=0)
    reachable = nx.descendants(H,s)|{s}
    useful = set(ends)
    for v in ends:
        useful.update(nx.ancestors(H,v))
    H = H.subgraph(reachable&useful).copy()
    return H,ends&set(H)


def flow(vertices,edges,starts,ends):
    H = nx.DiGraph()
    src,snk = object(),object()
    H.add_nodes_from([src,snk])
    for v in vertices:
        H.add_edge((v,0),(v,1),capacity=1)
    for u,v in edges:
        H.add_edge((u,1),(v,0),capacity=1)
    for u in starts:
        H.add_edge(src,(u,0),capacity=1)
    for v in ends:
        H.add_edge((v,1),snk,capacity=1)
    return nx.maximum_flow_value(H,src,snk)


def linkage(G,s,targets):
    H,Y = prepare(G,s,targets)
    if not Y:
        return 0,set()
    times = {u:set() for u in H}
    edges = []
    for u in reversed(list(nx.topological_sort(H))):
        if u in Y:
            times[u].add(0)
        for v in H[u]:
            for t in times[v]:
                a = t+H[u][v]['d']
                times[u].add(a)
                edges.append(((u,a),(v,t)))
    verts = [(u,t) for u in H for t in times[u]]
    return flow(verts,edges,[(s,t) for t in times[s]],[(u,0) for u in Y]),times[s]


def good(D):
    diffs = {}
    for a in D:
        for b in D:
            if b>a:
                used = diffs.setdefault(b-a,[])
                if any({a,b}.isdisjoint(pair) for pair in used):
                    return False
                used.append({a,b})
    return True


def independent(rows):
    # Each two-slot row imposes x_low = -label * x_high.
    V = set()
    adj = {}
    pins = set()
    for slots,label in rows:
        V.update(slots)
        if len(slots)==1:
            pins.add(slots[0])
        else:
            a,b = slots
            adj.setdefault(a,[]).append((b,label,-1))
            adj.setdefault(b,[]).append((a,label,1))
    values = {}
    rank = len(V)
    for u in V:
        if u in values:
            continue
        forced = False
        values[u] = (1,Counter())
        stack = [u]
        while stack:
            v = stack.pop()
            forced |= v in pins
            sign,old = values[v]
            for w,key,delta in adj.get(v,[]):
                new = old.copy()
                new[key] += delta
                val = (-sign,new)
                if w not in values:
                    values[w] = val
                    stack.append(w)
                elif values[w]!=val:
                    forced = True
        rank -= int(not forced)
    return rank==len(rows)


def common(E,A,B):
    I = frozenset()
    while True:
        H = nx.DiGraph()
        src,snk = object(),object()
        H.add_nodes_from((src,snk))
        for x in E-I:
            if A(I|{x}):
                H.add_edge(src,x)
            if B(I|{x}):
                H.add_edge(x,snk)
            for y in I:
                J = I-{y}|{x}
                if A(J):
                    H.add_edge(y,x)
                if B(J):
                    H.add_edge(x,y)
        if not nx.has_path(H,src,snk):
            return I
        I = I.symmetric_difference(nx.shortest_path(H,src,snk)[1:-1])
        assert A(I) and B(I)


def exact(G,s,targets):
    H,Y = prepare(G,s,targets)
    if not Y:
        return 0
    order = list(nx.topological_sort(H))
    suffix = {}
    for u in reversed(order):
        if u in Y:
            suffix[u] = 0
        elif all(v in suffix for v in H[u]):
            costs = {suffix[v]+H[u][v]['d'] for v in H[u]}
            if len(costs)==1:
                suffix[u] = costs.pop()
    if s in suffix:
        return 1
    prefix,label = {},{}
    for u in order:
        if u in suffix:
            continue
        parents = list(H.predecessors(u))
        A = {0} if u==s else {t+H[v][u]['d'] for v in parents for t in prefix[v]}
        if len(A)>2:
            raise ValueError('more than two prefix delays')
        prefix[u] = sorted(A)
        label[u] = None
        if len(A)==2:
            labels = {label[v] for v in parents}
            label[u] = next(iter(labels)) if len(labels)==1 and None not in labels else object()
    cut = {(u,v):(tuple(t+H[u][v]['d']+suffix[v] for t in prefix[u]),label[u])
           for u,v in H.edges if u in prefix and v in suffix}
    downstream = H.subgraph(suffix)
    @lru_cache(None)
    def A(I):
        return independent([cut[e] for e in I])
    @lru_cache(None)
    def B(I):
        return flow(suffix,downstream.edges,[v for u,v in I],Y)==len(I)
    return len(common(set(cut),A,B))


def symbolic(G,s,targets):
    from itertools import combinations,product
    x = {e:5**k for k,e in enumerate(G.edges)}
    assert len(targets)<=4  # carry-free edge multiset encoding
    paths = {}
    for u in targets:
        paths[u] = []
        for path in nx.all_simple_paths(G,s,u):
            t,f = 0,0
            for a,b in zip(path,path[1:]):
                t += G[a][b]['d']
                f += x[a,b]
            paths[u].append((t,f))
    for k in range(len(targets),0,-1):
        for S in combinations(targets,k):
            coeff = Counter()
            for choices in product(*(paths[u] for u in S)):
                slots,mon = zip(*choices)
                if len(set(slots))<k:
                    continue
                sign = (-1)**sum(i>j for i,j in combinations(slots,2))
                coeff[tuple(sorted(slots)),sum(mon)] += sign
            if any(coeff.values()):
                return k
    return 0


if __name__=='__main__':
    G = nx.DiGraph()
    for u,v,t in [(0,1,0),(0,2,1),(2,1,1),(0,3,0),(0,4,1),(4,3,0),
                  (1,5,0),(1,6,1),(3,7,0),(3,8,1),(8,9,1)]:
        G.add_edge(u,v,d=t)
    X = {5,6,7,9}
    assert linkage(G,0,X)==(4,{0,1,2,3})
    assert exact(G,0,X)==symbolic(G,0,X)==3
    print('four-slot cancellation verified')
    rng = Random(375)
    passed = sharp = 0
    for _ in range(200):
        G = nx.DiGraph()
        G.add_nodes_from(range(8))
        for i in G:
            for j in range(i+1,8):
                if rng.randrange(3)==0:
                    G.add_edge(i,j,d=rng.choice([0,0,1,1,2]))
        X = {4,5,6,7}
        k,D = linkage(G,0,X)
        if not D:
            continue
        ref = symbolic(G,0,X)
        assert ref<=k
        if good(D):
            assert ref==k
            sharp += 1
        try:
            ans = exact(G,0,X)
        except ValueError as exc:
            assert str(exc)=='more than two prefix delays' and not good(D)
            continue
        assert ref==ans
        passed += 1
    print('rank comparisons',passed,'restricted linkage comparisons',sharp)

