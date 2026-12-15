"""Construct a raw slice for four Tutte inverse labels.
Python >=3.10, assertions, NetworkX, local slotpivot.py and skewsite.py.
Input is a simple undirected graph with integer labels and a perfect
matching. All weights are upper triangular in increasing label order.
"""
from itertools import combinations
from random import Random
import networkx as nx

from skewsite import P, inv, put, rank, zeros
from slotpivot import _augment

PAIR = list(combinations(range(4), 2))


def edge(i, j):
    return (i, j) if i < j else (j, i)


def pm(G, omit=()):
    H = G.subgraph(set(G)-set(omit))
    M = nx.max_weight_matching(H, maxcardinality=True, weight=None)
    return {edge(*e) for e in M} if 2*len(M) == len(H) else None


def across(G, A, B):
    """Perfect path matching via the even-factor routine of slotpivot."""
    arcs = [(u, v) for u in G if u not in B for v in G[u] if v not in A]
    factor = set()
    while len(factor) < len(G)-2:
        factor = _augment(arcs, factor)
        if factor is None:
            return None
    return {edge(*e) for e in factor}


def vector_basis(rows):
    keep = []
    for i, row in enumerate(rows):
        if rank([rows[j] for j in keep]+[row]) > len(keep):
            keep.append(i)
    return keep


def subsets(G, T):
    a, b, c, d = T
    return [{u} for u in T] if len(G) % 2 else [set(), {a,b}, {a,c}, {a,d}]


def pf_of(labels, weights):
    """Skew pair elimination. Zero entries need no division."""
    n = len(labels)
    A = zeros(n, n)
    for i, j in combinations(range(n), 2):
        a, b = labels[i], labels[j]
        put(A, i, j, weights.get(edge(a, b), 0)*(1 if a < b else -1))
    out = 1
    for i in range(0, n, 2):
        k = next((j for j in range(i+1, n) if A[i][j]), None)
        if k is None:
            return 0
        if k != i+1:
            A[k], A[i+1] = A[i+1], A[k]
            for row in A:
                row[k], row[i+1] = row[i+1], row[k]
            out *= -1
        x = A[i][i+1]
        out = out*x % P
        z = pow(x, -1, P)
        for a, b in combinations(range(i+2, n), 2):
            put(A, a, b, A[a][b]+z*(A[i][b]*A[i+1][a]-A[i][a]*A[i+1][b]))
    return out


def products(G, T, weights):
    rest = sorted(set(G)-set(T))
    result = []
    for j, S in enumerate(subsets(G, T)):
        x = pf_of([v for v in T if v not in S]+rest, weights)
        y = pf_of([v for v in T if v in S]+rest, weights)
        result.append((-1)**j*x*y % P)
    assert sum(result) % P == 0
    return result


def span(G, T):
    """Use all seven cut predicates. Return independent forest points."""
    E = sorted(edge(*e) for e in G.edges)
    found = []
    for S in subsets(G, T):
        M, N = pm(G, S), pm(G, set(T)-S)
        if M is not None and N is not None:
            found.append(M | N)
    for b in T[1:]:
        A = {T[0], b}
        F = across(G, A, set(T)-A)
        if F is not None:
            found.append(F)
    points, rows = [], []
    for F in found:
        H = nx.Graph()
        H.add_edges_from(F)
        used = set().union(*(nx.node_connected_component(H, a) for a in T))
        W = {e for e in F if e[0] in used} | pm(G, used)
        p = {e: int(e in W) for e in E}
        row = products(G, T, p)
        assert sum(x != 0 for x in row) == 2
        if rank(rows+[row]) > len(rows):
            rows.append(row)
            points.append(p)
    return points, rows


def merge(points, conditions, names):
    """Coordinatewise specialization, keeping each predicate at its point."""
    pts = [dict(p) for p in points]
    for name in names:
        for x in range(P):
            for p in pts:
                p[name] = x
            if all(test(p) for test, p in zip(conditions, pts)):
                break
        else:
            raise AssertionError("field too small")
    return pts


def projective_rank(G, T, p):
    rows = [products(G, T, p)]
    for e in p:
        # Symmetric difference is twice the first derivative (degree <=2).
        u, v = dict(p), dict(p)
        u[e] += 1
        v[e] -= 1
        rows.append([(x-y) % P for x, y in zip(products(G,T,u), products(G,T,v))])
    return rank(rows)


def projective_point(G, T):
    """Achieve the full coefficient span by value and first derivatives."""
    prefix = {}
    while True:
        points, rows = span(G, T)
        r = len(rows)
        if r <= 1:
            p = points[0] if r else {edge(*e): 0 for e in G.edges}
            return prefix | p
        v = T[0]
        star = [edge(v, u) for u in G[v]]
        branches = []
        for u in G[v]:
            e = edge(v, u)
            H = G.copy()
            H.remove_edges_from([f for f in star if f != e])
            Pts, V = span(H, T)
            if len(V) == r:
                assert u not in T
                prefix.update({f: int(f == e) for f in star})
                H.remove_node(v)
                G, T = H, [u]+T[1:]
                break
            if V:
                branches.append((e, H, Pts[0], V))
        else:
            rest = set(points[0])-set(star)
            large = next((b for b in branches if len(b[3]) == 2), None)
            if large:
                assert r == 3
                e, H, _, V = large
                p = projective_point(H, T)
                assert p[e]
                p[e] = 1
                p.update({f: 0 for f in star if f != e})
                off = next(q for q in points if rank(V+[products(G,T,q)]) == 3)
                p, _ = merge([p, off],
                             [lambda w: any(products(G,T,w)) and
                              projective_rank(H,T,{j:x for j,x in w.items()
                                                    if j not in star or j == e}) == 2,
                              lambda w: rank(V+[products(G,T,w)]) == 3], rest)
            else:
                chosen = vector_basis([V[0] for _, _, _, V in branches])
                assert len(chosen) == r
                pts = [branches[i][2] for i in chosen]
                ok = [lambda w: any(products(G,T,w))]*r
                p = merge(pts, ok, rest)[0]
                active = {branches[i][0] for i in chosen}
                p.update({f: int(f in active) for f in star})
            assert any(products(G, T, p))
            assert projective_rank(G, T, p) == r
            return prefix | p


def slice_four(G, T):
    """Return dimension, specialization, free edges, support, signed span."""
    T = list(T)
    assert len(T) == len(set(T)) == 4 and set(T) <= set(G)
    assert not G.is_directed() and not G.is_multigraph()
    assert not nx.number_of_selfloops(G) and pm(G) is not None
    edges = sorted(edge(*e) for e in G.edges)
    _, rows = span(G, T)
    p = projective_point(G, T)
    assert set(p) == set(edges)
    pts = [p]
    conditions = [lambda w: projective_rank(G,T,w) == len(rows)]
    support = []
    for S in [()]+list(combinations(T, 2)):
        M = pm(G, S)
        if M is not None:
            pts.append({e: int(e in M) for e in edges})
            conditions.append(lambda w, labels=sorted(set(G)-set(S)): pf_of(labels, w) != 0)
            if S:
                support.append(S)
    w = merge(pts, conditions, edges)[0]
    order = T+sorted(set(G)-set(T))
    idx = {v: i for i, v in enumerate(order)}
    C = zeros(len(G), len(G))
    for a, b in edges:
        put(C, idx[a], idx[b], w[a,b])
    R = inv(C)
    jac = [[(R[i][idx[b]]*R[idx[a]][j]-R[i][idx[a]]*R[idx[b]][j]) % P
            for i, j in PAIR] for a, b in edges]
    live = [edges[i] for i in vector_basis(jac)]
    pairs = sum((T[i], T[j]) in support and (T[k], T[l]) in support
                for i,j,k,l in [(0,1,2,3),(0,2,1,3),(0,3,1,2)])
    d = len(support)-max(pairs-1, 0)+max(len(rows)-1, 0)
    assert len(live) == d
    return d, w, live, support, rows

def tests():
    from collections import Counter
    rng = Random(70021)
    dims = Counter()
    for n in [4, 6, 8]:
        for _ in range(32):
            G = nx.empty_graph(n)
            G.add_edges_from((i, i+1) for i in range(0, n, 2))
            G.add_edges_from(e for e in combinations(range(n), 2) if rng.randrange(3) == 0)
            T = rng.sample(range(n), 4)
            d, w, live, support, rows = slice_four(G, T)
            dims[d] += 1
            for _ in range(4):
                sample = {e:rng.randrange(1, P) for e in w}
                assert rank(rows+[products(G, T, sample)]) == len(rows)
    print("random graphs by slice dimension", sorted(dims.items()))
    types = Counter()

    def check(extra, direct, pairs, d, kind, partner=None):
        G = nx.empty_graph(10 if extra else 8)
        G.add_edges_from((i, i+4) for i in range(4))
        G.add_edges_from((i+4, j+4) for i, j in direct)
        if extra:
            G.add_edge(8, 9)
            G.add_edges_from((i+4, 8+j) for i, j in extra)
        got, _, _, support, rows = slice_four(G, range(4))
        assert set(support) == set(pairs) and got == d
        if kind == "cross":
            assert all((row[0]+row[partner]) % P == 0 for row in rows)
        if kind == "pfaffian":
            assert all(row[0] == 0 for row in rows)
        types[kind] += 1

    for mask in range(64):
        E = [e for i, e in enumerate(PAIR) if mask >> i & 1]
        check([], E, E, len(E), "free")
    for a in [1, 2, 3]:
        X = {0, a}
        Y = set(range(4))-X
        between = [e for e in PAIR if len(X & set(e)) == 1]
        within = [e for e in PAIR if e not in between]
        for mask in range(4):
            E = [e for i, e in enumerate(within) if mask >> i & 1]
            check([(i,int(i in Y)) for i in range(4)], E, E+between, 3+len(E), "cross", a)
    check([(i,j) for i in range(4) for j in range(2)], [], PAIR, 5, "pfaffian")
    print("four-pin models", sorted(types.items()))


if __name__ == "__main__":
    tests()
