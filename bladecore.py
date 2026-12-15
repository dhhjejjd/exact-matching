"""Odd-site reduction for Exact Matching. See bladecore.md.
Python 3.10+, NetworkX, foldspan.py. The optional sampler uses SymPy.
"""
from itertools import combinations
from random import Random
from collections import Counter
import networkx as nx
from foldspan import reduced


def match(G):
    return nx.max_weight_matching(G, maxcardinality=True)


def perfect(G):
    return 2 * len(match(G)) == len(G)


def regions(G, T):
    H = G.subgraph(set(G) - T)
    size = len(match(H))
    D = {v for v in H if len(match(H.subgraph(set(H)-{v}))) == size}
    A = {w for v in D for w in H[v]} - D
    return sorted(A | T), list(nx.connected_components(H.subgraph(D)))


def structure(G, Q, sites):
    """Graph of regions and supplies only. Keep labels disjoint."""
    S = set().union(*sites)
    H = G.subgraph(S | set(Q)).copy()
    H.remove_edges_from(list(H.subgraph(Q).edges))
    return H


def contacts(H, Q, sites):
    return [{v: set(H[v]) & set(Q) for v in D if set(H[v]) & set(Q)}
            for D in sites]


def test(H, Q, sites, N, triple=None, omit=()):
    """Only one uncontracted site, requiring three exits, or all markers."""
    r = len(Q)-len(sites)-2*int(triple is not None)
    if r < len(omit):
        return False
    P = set(Q)-set(omit)
    J = nx.Graph()
    J.add_nodes_from(P)
    for i, D in enumerate(sites):
        if i == triple:
            J.add_nodes_from(D)
            J.add_edges_from(H.subgraph(D).edges)
            J.add_edges_from((v,q) for v in N[i] for q in N[i][v] & P)
        else:
            z = ('marker',i)
            J.add_node(z)
            J.add_edges_from((z,q) for q in P & set().union(*N[i].values()))
    for j in range(r-len(omit)):
        z = ('pad',j)
        J.add_node(z)
        J.add_edges_from((z,q) for q in P)
    return perfect(J)


def small_cluster(Q,sites,N,i):
    """Minimum supply surplus among sets of markers containing i."""
    s,t = object(),object()
    flow = nx.DiGraph()
    big = len(Q)+len(N)+1
    for j,P in enumerate(N):
        z = ('m',j)
        flow.add_edge(s,z,capacity=big if i==j else 1)
        for q in set().union(*P.values()):
            flow.add_edge(z,q,capacity=big)
    for q in Q:
        flow.add_edge(q,t,capacity=1)
    _,(L,_) = nx.minimum_cut(flow,s,t)
    return [j for j in range(len(sites)) if ('m',j) in L], sorted(set(Q) & L)


def replace_cluster(H,Q,sites,N,i):
    Z,W = small_cluster(Q,sites,N,i)
    d = len(W)-len(Z)
    if d > 3:
        return None
    if d < 2:
        return []
    def ok(omit,active):
        return test(H,W,[sites[j] for j in Z],[N[j] for j in Z],
                    Z.index(i) if active else None,omit)
    holes = [(v,) for v in W] if d==3 else [()]
    good = {X for X in holes if ok(X,True)}
    covered = set()
    pairs = []
    for a,b in combinations(W,2):
        if covered == good:
            break
        possible = {X for X in holes if a not in X and b not in X
                    and ok(X+(a,b),False)}
        if possible <= good and possible-covered:
            pairs.append((a,b))
            covered.update(possible)
    assert covered == good
    return pairs


def plan(H, Q, sites, keep=None):
    """Keep=None for deterministic rules. Otherwise keep only sampled sites."""
    N = contacts(H,Q,sites)
    assert test(H,Q,sites,N)
    out = []
    for i, D in enumerate(sites):
        P = N[i]
        neighbors = set().union(*P.values())
        anchor = next((v for v in P if P[v] == neighbors), None)
        if keep is not None:
            op = ('whole' if i in keep else 'marker', None)
        elif len(P) <= 2:
            op = ('marker', None)
        elif anchor is not None:
            op = ('anchor', anchor)
        elif len(P)-len(D-set(P))+2*len(match(H.subgraph(D-set(P)))) <= 3:
            op = ('triple',None)
        elif not test(H,Q,sites,N,i):
            op = ('marker', None)
        else:
            required = [q for q in Q if not test(H,Q,sites,N,i,[q])]
            pair = next((p for p in combinations(required,2)
                         if test(H,Q,sites,N,omit=p)), None)
            if pair:
                op = ('links',[pair])
            else:
                L = replace_cluster(H,Q,sites,N,i)
                op = ('links',L) if L is not None else ('whole',None)
        out.append(op)
    return out


def transform(H, Q, sites, ops):
    """Use private labels for auxiliary vertices. Parallel blue edges coalesce."""
    N = contacts(H,Q,sites)
    F = nx.Graph()
    F.add_nodes_from(Q, h=1)
    for i, (D,(kind,opt)) in enumerate(zip(sites,ops)):
        P = N[i]
        z = ('m',i)
        if kind not in ('whole','triple'):
            F.add_node(z,h=-1)
            F.add_edges_from((z,q) for q in set().union(*P.values()))
        if kind == 'links':
            F.add_edges_from(opt)
        if kind in ('whole','anchor'):
            R = D if kind == 'whole' else D-{opt}
            F.add_nodes_from(R,h=0)
            F.add_edges_from(H.subgraph(R).edges)
            F.add_edges_from((v,q) for v in R & P.keys() for q in P[v])
        if kind == 'triple':
            W, parts = regions(H.subgraph(D),set(P))
            d = len(W)-len(parts)
            assert d in (1,3)
            F.add_nodes_from(W,h=-1)
            for j,U in enumerate(parts):
                y = ('d',i,j)
                F.add_node(y,h=1)
                F.add_edges_from((y,q) for q in W if set(H[q]) & U)
            F.add_edges_from((v,q) for v in P for q in P[v])
            if d == 3:
                a,b = ('a',i),('b',i)
                F.add_nodes_from([a,b],h=1)
                F.add_edge(a,b)
                F.add_edges_from((x,v) for x in (a,b) for v in P)
    return F


def solve(n, blue, red, stats=None, rng=None):
    """Map each attainable red count to (blue edges, red edges).
    Vertices 0,...,n-1. Simple per color. Pass rng only for sampled mode.
    """
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(blue)
    G.add_edges_from(red)
    if not perfect(G):
        return {}
    T = {x for e in red for x in e}
    Q, sites = regions(G,T)
    H = structure(G,Q,sites)
    keep = None if rng is None else sample(H,Q,sites,rng)
    ops = plan(H,Q,sites,keep)
    if stats is not None:
        stats.update(k for k,_ in ops)
    F = transform(H,Q,sites,ops)
    S = set().union(*sites)
    F.add_nodes_from(set(G)-S-set(Q),h=0)
    index = {x:i for i,x in enumerate(F)}
    b = [F.nodes[x]['h'] for x in F]
    E = [(x,y,0,True) for x,y in F.edges]
    E.extend((x,y,c,False) for c,L in enumerate((blue,red)) for x,y in L
             if x not in S and y not in S)
    res = reduced(b,[(index[x],index[y],c) for x,y,c,_ in E])
    answers = {}
    for k,ids in res.items():
        outer = [(x,y,c) for j in ids for x,y,c,local in [E[j]] if not local]
        occupied = {x for u,v,_ in outer for x in (u,v)}
        J = H.subgraph(S | (set(Q)-occupied))
        M = match(J)
        assert 2*len(M) == len(J)
        answers[k] = (list(M)+[(x,y) for x,y,c in outer if not c],
                      [(x,y) for x,y,c in outer if c])
    return answers


def sample(H,Q,sites,rng,bound=2**60):
    """One rational specialization. Return all sites on a singular pivot."""
    import sympy as sp
    n = len(Q)
    a, B = [], []
    for D in sites:
        V = sorted(D)
        L = V+Q
        K = sp.zeros(len(L))
        for u,v in combinations(range(len(L)),2):
            if H.has_edge(L[u],L[v]):
                K[u,v] = rng.randrange(1,bound+1)
                K[v,u] = -K[u,v]
        h = len(V)-1
        if h:
            A = K[:h,:h]
            if not A.det():
                return set(range(len(sites)))
            W = K[:h,h:]
            R = K[h:,h:] + W.T*A.inv()*W
        else:
            R = K
        a.append(R[0,1:].T)
        B.append(R[1:,1:])
    if not a:
        return set()
    A = sp.Matrix.hstack(*a)
    if A.rank() < len(sites):
        return set(range(len(sites)))
    U = A.T.nullspace()
    if len(U) < 2:
        return set()
    P = sp.Matrix.hstack(*U)
    cols = []
    for b in B:
        M = P.T*b*P
        cols.append(sp.Matrix([M[i,j] for i,j in combinations(range(len(U)),2)]))
    return set(sp.Matrix.hstack(*cols).rref()[1])


def masks(G,Q):
    return {frozenset(X) for k in range(len(Q)+1) for X in combinations(Q,k)
            if perfect(G.subgraph(set(G)-(set(Q)-set(X))))}


def check_interface(H,Q,sites,stats,rng):
    N = contacts(H,Q,sites)
    if not test(H,Q,sites,N):
        assert not masks(H,Q)
        return
    want = masks(H,Q)
    ops = plan(H,Q,sites)
    stats.update(k for k,_ in ops)
    assert masks(transform(H,Q,sites,ops),Q) == want
    keep = sample(H,Q,sites,rng)
    r = len(Q)-len(sites)
    assert len(keep) <= r*(r-1)//2
    assert masks(transform(H,Q,sites,plan(H,Q,sites,keep)),Q) == want
    for i in range(len(sites)):
        L = replace_cluster(H,Q,sites,N,i)
        if L is not None:
            alt = [('whole',None)]*len(sites)
            alt[i] = ('links',L)
            assert masks(transform(H,Q,sites,alt),Q) == want
            stats['cluster'] += 1


def brute(V,edges):
    if not V:
        return {0}
    x = min(V)
    return {k+c for a,b,c in edges if x in (a,b) and {a,b} <= V
            for k in brute(V-{a,b},edges)}


def check_graph(n,blue,red,stats,rng):
    E = [(u,v,c) for c,L in enumerate((blue,red)) for u,v in L]
    want = brute(set(range(n)),E)
    for sample_rng in [None,rng]:
        ans = solve(n,blue,red,stats,sample_rng)
        assert set(ans) == want
        for k,(B,R) in ans.items():
            assert len(R) == k
            assert sorted(v for e in B+R for v in e) == list(range(n))
            for L,F in [(B,blue),(R,red)]:
                assert all((u,v) in F or (v,u) in F for u,v in L)
    stats['graphs'] += 1


def checks():
    rng = Random(234210)
    stats = Counter()
    for _ in range(65):
        Q = list(range(rng.randrange(3,7)))
        H = nx.Graph()
        H.add_nodes_from(Q)
        sites = []
        for i in range(rng.randrange(1,4)):
            V = list(range(len(H),len(H)+rng.choice([3,5,7])))
            nx.add_cycle(H,V)
            H.add_edge(V[0],i)
            H.add_edges_from((v,q) for v in V for q in Q if rng.random()<.31)
            sites.append(set(V))
        check_interface(H,Q,sites,stats,rng)
    # Sharpness with a private supply at each triangle.
    for r in range(2,6):
        H = nx.Graph()
        pairs = list(combinations(range(r),2))
        Q = list(range(r+len(pairs)))
        H.add_nodes_from(Q)
        sites = []
        for j,(a,b) in enumerate(pairs):
            V = list(range(len(H),len(H)+3))
            nx.add_cycle(H,V)
            H.add_edges_from(zip(V,(a,b,r+j)))
            sites.append(set(V))
        assert sample(H,Q,sites,rng) == set(range(len(pairs)))
        for j,(a,b) in enumerate(pairs):
            U = set(range(r))-{a,b}
            assert perfect(H.subgraph(set(H)-U))
            ops = [('whole',None)]*len(sites)
            ops[j] = ('marker',None)
            F = transform(H,Q,sites,ops)
            assert not perfect(F.subgraph(set(F)-U))
    # A pentagon with only three spare supplies in its marker cluster.
    Q = list(range(5))
    H = nx.Graph()
    nx.add_cycle(H,range(5,10))
    H.add_edges_from((j,j+5) for j in Q)
    H.add_edges_from((10,j) for j in Q)
    check_interface(H,Q,[set(range(5,10)),{10}],stats,rng)
    # A compulsory pair modulo markers. Three supplies are occupied by
    # singleton sites, leaving only consecutive pentagon ports 0,1,2.
    Q = list(range(8))
    H = nx.Graph()
    H.add_nodes_from(Q)
    nx.add_cycle(H,range(8,13))
    H.add_edges_from((8+j,j) for j in range(5))
    H.add_edges_from([(13,3),(14,4),(15,5)])
    sites = [set(range(8,13)),{13},{14},{15}]
    assert plan(H,Q,sites)[0] == ('links',[(0,1)])
    check_interface(H,Q,sites,stats,rng)
    # An inner deficiency with two odd components and a nonempty A part.
    H = nx.Graph()
    Q = list(range(4))
    nx.add_cycle(H,range(4,11))
    H.add_edges_from((4+j,j) for j in Q)
    check_interface(H,Q,[set(range(4,11))],stats,rng)
    # No deterministic reduction in the example with four common supplies.
    H = nx.Graph()
    Q = list(range(7))
    H.add_nodes_from(Q)
    sites = []
    for j in range(3):
        V = list(range(len(H),len(H)+5))
        nx.add_cycle(H,V)
        H.add_edges_from(zip(V,[j+4,0,1,2,3]))
        sites.append(set(V))
    assert plan(H,Q,sites) == [('whole',None)]*3
    check_interface(H,Q,sites,stats,rng)
    # Compare full spectra and returned matchings, including parallel colors.
    for _ in range(95):
        n = rng.choice([2,4,6,8,10])
        E = list(combinations(range(n),2))
        blue = [e for e in E if rng.random()<.39]
        red = [e for e in E if rng.random()<.15][:3]
        check_graph(n,blue,red,stats,rng)
    for n in [3,5]:
        blue = [(j,(j+1)%n) for j in range(n)]+[(j,n+j) for j in range(n)]
        red = list(combinations(range(n,2*n),2))
        check_graph(2*n,blue,red,stats,rng)
    print('Passed',dict(stats))


if __name__ == '__main__':
    checks()

