"""Cubic matching trades and total compression on promised simple solid supports.
Python 3.10+, NetworkX and SymPy. Vertices are range(n), edges are i<j.
"""
from collections import Counter
from itertools import combinations, product
from random import Random

import networkx as nx
from sympy import Matrix


def perfect(n, edges, costs=None, force=None):
    g = nx.Graph()
    g.add_nodes_from(range(n))
    g.add_weighted_edges_from((u,v,0 if costs is None else costs[u,v]) for u,v in edges)
    if force is not None:
        g.remove_nodes_from(force)
    P = nx.max_weight_matching(g, maxcardinality=True)
    if 2*len(P) != len(g):
        return None
    M = frozenset(tuple(sorted(e)) for e in P)
    return M if force is None else M | {force}


def chain(n, E):
    """Each step stores the live support, a facet pivot and an off-facet point."""
    def support(edges):
        d = {e:perfect(n,edges,force=e) for e in sorted(edges)}
        return {e:M for e,M in d.items() if M is not None}
    if perfect(n,E) is None:
        raise ValueError('no perfect matching')
    live = support(E)
    steps = []
    while len(live) > n//2:
        options = []
        for e in live:
            H = support(live.keys()-{e})
            if H:
                options.append((len(H),e,H))
        _,e,H = max(options, key=lambda t:t[:2])
        steps.append((frozenset(live), e, live[e]))
        live = H
    base = frozenset(live)
    # Flip only the cycle with this pivot, avoiding unrelated sample changes.
    for i,(S,e,M) in enumerate(steps):
        cycles = nx.Graph()
        cycles.add_edges_from(M ^ base)
        C = nx.node_connected_component(cycles,e[0])
        steps[i] = S,e,base ^ {f for f in M ^ base if f[0] in C}
    return steps, base


def cubic_checks(E,pm,base,steps,stats):
    """Test integer generation directly by all trades on up to three points."""
    from itertools import combinations_with_replacement
    from sympy.matrices.normalforms import smith_normal_form
    from sympy import ZZ
    # Incidence coordinates on base and the off-facet points are independent.
    # Their complement parametrizes the relation lattice by triangularity.
    pivots = {base} | {M for S,e,M in steps}
    free = [i for i,M in enumerate(pm) if M not in pivots]
    if not free:
        return
    relations = []
    for size in [2,3]:
        seen = {}
        for I in combinations_with_replacement(range(len(pm)),size):
            edges = tuple(sorted(e for i in I for e in pm[i]))
            if edges in seen:
                J = seen[edges]
                relations.append([I.count(i)-J.count(i) for i in free])
            else:
                seen[edges] = I
        if size == 2 and Matrix(relations).rank() < len(free):
            stats['need_cubics'] += 1
    D = smith_normal_form(Matrix(relations),domain=ZZ)
    assert D.rows >= len(free) and all(abs(D[i,i])==1 for i in range(len(free)))
    stats['nontrivial_lattices'] += 1


def triangle_graph():
    # a,u,g,v,b have labels 5,6,7,8,9. J is a pentagon.
    G = nx.cycle_graph(5)
    G.add_edges_from([(5,6),(6,7),(7,8),(8,9),(6,8),(7,1),(7,3),
                      (5,0),(5,2),(9,0),(9,4)])
    return G


def local_check(G,stats):
    # Direct two-summand search, without the stable-set argument.
    assert bvn(G)
    e = (6,8)
    pm = list(enumerate_pm(G))
    outside = [M for M in pm if e in M]
    face = [M for M in pm if e not in M]
    assert len(outside)==4
    sums = {tuple(sorted((*A,*B))) for A,B in product(face,repeat=2)}
    def hop(A,B):
        return any(tuple(sorted((*A,*P))) == tuple(sorted((*B,*Q)))
                   for P,Q in product(sums,repeat=2))
    for A,B in combinations(outside,2):
        assert any(hop(A,C) and hop(C,B) for C in outside)
        stats['triangle_pairs'] += 1


def total(w,M):
    return sum(w[e] for e in M)


def compress(n, w, data=None):
    """Return an integer code by edge, and rational decoding coefficients.
    Each component cost has range at most 2*H. No spectrum or s is supplied.
    """
    steps,base = chain(n,w) if data is None else data
    origin = total(w,base)
    sample = [total(w,M)-origin for _,_,M in steps]
    vals = sorted(set(sample)-{0})
    if not vals:
        return dict.fromkeys(w,0), (origin,1,(),())
    H = 1
    while True:
        vecs, forms, lows = [], [], []
        for v in product(range(-H,H+1),repeat=len(vals)):
            if Matrix(vecs+[v]).rank() == len(vecs):
                continue
            f = dict.fromkeys(w,0)
            label = dict(zip(vals,v))
            for (_,e,M),b in reversed(list(zip(steps,sample))):
                f[e] = label.get(b,0)-total(f,M)
            assert total(f,base) == 0
            lo = total(f,perfect(n,w,{e:-a for e,a in f.items()}))
            hi = total(f,perfect(n,w,f))
            if hi-lo > 2*H:
                continue
            vecs.append(v)
            forms.append(f)
            lows.append(lo)
            if Matrix(vecs+[vals]).rank() == len(vecs):
                coeff = Matrix(vecs).T.gauss_jordan_solve(Matrix(vals))[0]
                radix = 2*H+1
                code = {e:sum(a[e]*radix**i for i,a in enumerate(forms)) for e in w}
                return code, (origin,radix,tuple(lows),tuple(coeff))
        H += 1


def decode(value, info):
    origin,radix,lows,coeff = info
    ans = origin
    for lo,a in zip(lows,coeff):
        digit = (value-lo)%radix + lo
        ans += a*digit
        value = (value-digit)//radix
    assert value == 0 and int(ans) == ans
    return int(ans)


def enumerate_pm(G):
    if not G:
        yield frozenset()
        return
    u = min(G)
    for v in G[u]:
        for M in enumerate_pm(G.subgraph(set(G)-{u,v}).copy()):
            yield M | {tuple(sorted((u,v)))}


def bvn(G):
    # A nonintegral fractional one-factor vertex uses at least two odd cycles.
    # Check all vertex partitions into odd cycles and single edges.
    if not G:
        return True
    u = min(G)
    for v in G[u]:
        if not bvn(G.subgraph(set(G)-{u,v})):
            return False
    def cycle(path):
        t = path[-1]
        if len(path) >= 3 and len(path)%2 and G.has_edge(t,u):
            K = G.subgraph(set(G)-set(path))
            # Odd remaining order, check fractional feasibility by double cover.
            B = nx.Graph()
            B.add_edges_from(((a,0),(b,1)) for a in K for b in K[a])
            if len(nx.max_weight_matching(B,maxcardinality=True)) == len(K):
                return True
        return any(cycle(path+[v]) for v in G[t] if v not in path)
    return not cycle([u])


def test():
    stats = Counter()
    rng = Random(762)
    local_check(triangle_graph(),stats)
    extra = nx.Graph([(0,1),(1,2),(0,2),(3,4),(3,5),(4,5),(0,4),(0,5),(1,3),(2,3)])
    assert not bvn(extra)
    for G in nx.graph_atlas_g()+[nx.wheel_graph(8),nx.complete_bipartite_graph(4,4),
                                triangle_graph(),extra]:
        n = len(G)
        if not n or n%2 or (G is not extra and not bvn(G)):
            continue
        pm = list(enumerate_pm(G))
        if not pm:
            continue
        E = {tuple(sorted(e)) for e in G.edges}
        steps,base = chain(n,E)
        assert len(steps)+1 == Matrix([[int(e in M) for e in E] for M in pm]).rank()
        stats['graphs'] += 1
        cubic_checks(E,pm,base,steps,stats)
        for _ in range(2):
            w = {e:rng.choice([0,0,10**45+7,-13]) for e in sorted(E)}
            if len({total(w,M) for M in pm}) > 5:
                continue
            code,info = compress(n,w,(steps,base))
            for M in pm:
                assert decode(total(code,M),info) == total(w,M)
                stats['decoded'] += 1
    # Five equal independent gains force span at least five for any
    # nonconstant form assigning the same digit to equal sample values.
    G = nx.disjoint_union_all([nx.cycle_graph(4) for _ in range(5)])
    w = {tuple(sorted(e)):0 for e in G.edges}
    for i in range(0,20,4):
        w[i,i+1] = 10**80+1
    code,info = compress(20,w)
    assert info[1] == 7
    for M in enumerate_pm(G):
        assert decode(total(code,M),info) == total(w,M)
        stats['decoded'] += 1
    print(stats)


if __name__ == '__main__':
    test()
