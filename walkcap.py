"""Exact Matching by testing repeated visits in the mate digraph.
Python >=3.10. NetworkX is needed only for choosing a support match.
Edges (u,v,red,cost) use vertices 0..2*n-1. Reference is a list of edge IDs.
"""
from itertools import combinations
from math import isqrt
from random import Random


def mate_graph(n, edges, P):
    mate = {}
    for j in P:
        u, v = edges[j][:2]
        mate[u], mate[v] = (v, j), (u, j)
    assert len(P) == n and len(mate) == 2*n
    arcs = [[] for _ in mate]
    for i, (u, v, z, c) in enumerate(edges):
        assert u != v and z in (0, 1)
        if i not in P:
            for a, b in ((u, v), (v, u)):
                head, j = mate[b]
                arcs[a].append((head, j, z-edges[j][2], c-edges[j][3], i))
    return arcs


def improve(table, key, value):
    if key not in table or value[0] < table[key][0]:
        table[key] = value


def walks(arcs, n, delta, change, initial, compress=None):
    """Walk boundaries use start=pos=-1. Each transition records the head token."""
    layer = {(-1, -1, 0, initial): (0, ())}
    out = {}
    for length in range(n+1):
        nxt = {}
        for (start, pos, g, state), (price, trail) in layer.items():
            closed = start == pos
            if closed and g == delta:
                improve(out, state, (price, trail))
            if length == n:
                continue
            # A return to the start may always be closed and restarted there.
            for u in (range(len(arcs)) if closed else (pos,)):
                root = u if closed else start
                for v, j, z, c, i in arcs[u]:
                    if abs(g+z-delta) > n-length-1:
                        continue
                    new = change(state, j)
                    if new is not None:
                        improve(nxt, (root, v, g+z, new), (price+c, trail+((i, j),)))
        layer = compress(nxt) if compress else nxt
        if not layer:
            break
    return out


def markers(arcs, n, delta, P):
    """Bad-event implication at this target, on arbitrary relaxed walks."""
    # Fix the candidate violation e. Track all possible witnesses against
    # domination by f simultaneously in bitsets (one bit for each f in P).
    bits = {e: 1 << i for i, e in enumerate(P)}
    all_bits = (1 << n)-1
    active = set()
    below = {}
    for e in P:
        layer = {(-1, -1, 0, 0): (all_bits, all_bits)}
        escape = 0
        for length in range(n+1):
            nxt = {}
            for (start, pos, g, load), (zero, once) in layer.items():
                closed = start == pos
                if closed and g == delta and load == 2:
                    active.add(e)
                    escape |= once
                if length == n:
                    continue
                for u in (range(len(arcs)) if closed else (pos,)):
                    root = u if closed else start
                    for v, j, z, c, i in arcs[u]:
                        if abs(g+z-delta) > n-length-1:
                            continue
                        key = (root, v, g+z, min(2, load+(j == e)))
                        a, b = nxt.get(key, (0, 0))
                        # "once" means at most once. Keep empty pairs too:
                        # they still witness reachability of this state.
                        nxt[key] = (a | (zero & ~bits[j]), b | zero | (once & ~bits[j]))
            layer = nxt
            if not layer:
                break
        below[e] = {f for f in P if not escape & bits[f]}
    return sorted(e for e in active if all(
        e in below[f] and e <= f for f in below[e]))


def compression(H, budget):
    """Keep a cheapest exterior basis within each state and marker count."""
    p = max(2, len(H)+1)
    while any(p % i == 0 for i in range(2, isqrt(p)+1)):
        p += 1
    cache = {}

    def wedge(S):
        if S not in cache:
            v = {(): 1}
            for x in S:
                u = {}
                for inds, a in v.items():
                    for i in range(budget):
                        if i not in inds:
                            key = tuple(sorted(inds+(i,)))
                            sign = (-1)**sum(j > i for j in inds)
                            u[key] = (u.get(key, 0)+sign*a*pow(x, i, p)) % p
                v = u
            cache[S] = v
        return cache[S].copy()

    def compress(layer):
        cache.clear()
        bases = {}
        keep = {}
        for key, value in sorted(layer.items(), key=lambda kv: kv[1][0]):
            S = key[-1]
            B = bases.setdefault(key[:-1]+(len(S),), {})
            v = wedge(S)
            while v:
                pivot = min(v)
                a = v.pop(pivot)
                if not a:
                    continue
                if pivot not in B:
                    inv = pow(a, -1, p)
                    B[pivot] = {i: c*inv % p for i, c in v.items() if c}
                    keep[key] = value
                    break
                for i, c in B[pivot].items():
                    v[i] = (v.get(i, 0)-a*c) % p
        return keep
    return compress


def solve(n, edges, P, k, budget=None, use_basis=True, H=None):
    """No budget means unrestricted. With a budget solve the specified ball."""
    arcs = mate_graph(n, edges, P)
    delta = k-sum(edges[i][2] for i in P)
    if H is None:
        H = markers(arcs, n, delta, P)
    ids = {j: t for t, j in enumerate(H)}
    if budget is None:
        budget = len(H)
    budget = min(budget, len(H))

    def change(S, j):
        if j not in ids:
            return S
        if ids[j] in S or len(S) == budget:
            return None
        return S | {ids[j]}
    shrink = compression(H, budget) if use_basis and budget < len(H) else None
    table = walks(arcs, n, delta, change, frozenset(), shrink)
    if not table:
        return None
    value, trail = min(table.values())
    M = (set(P)-{j for i, j in trail}) | {i for i, j in trail}
    assert len(M) == n and {v for i in M for v in edges[i][:2]} == set(range(2*n))
    assert sum(edges[i][2] for i in M) == k
    cost = value+sum(edges[i][3] for i in P)
    assert cost == sum(edges[i][3] for i in M)
    return cost, M


def bracket(n, E, k):
    """Return a Lagrangian reference. None means outside the red range."""
    import networkx as nx

    def optimize(values):
        G = nx.Graph()
        G.add_nodes_from(range(2*n))
        for i, (a, b, _, _) in enumerate(E):
            if not G.has_edge(a, b) or G[a][b]["price"] > values[i]:
                G.add_edge(a, b, price=values[i], index=i)
        M = nx.min_weight_matching(G, weight="price")
        return {G[a][b]["index"] for a, b in M}

    r = [e[2] for e in E]
    costs = [e[3] for e in E]
    def red(M):
        return sum(r[i] for i in M)
    def cost(M):
        return sum(costs[i] for i in M)
    radix = 1+2*sum(map(abs, costs))
    A, B = [optimize([s*radix*z+c for z, c in zip(r, costs)]) for s in (1, -1)]
    if len(A) < n or not red(A) <= k <= red(B):
        return None
    while red(A) < k < red(B):
        d, h = red(B)-red(A), cost(B)-cost(A)
        C = optimize([d*c-h*z for z, c in zip(r, costs)])
        if d*(cost(C)-cost(A)) == h*(red(C)-red(A)):
            # A,B lie on a common supporting line.
            G = nx.Graph()
            for i in A ^ B:
                G.add_edge(*E[i][:2])
            for V in nx.connected_components(G):
                T = A ^ {i for i in A ^ B if E[i][0] in V}
                if red(T) > k:
                    return A
                A = T
                if red(A) == k:
                    return A
            raise AssertionError("missing crossing")
        assert red(A) < red(C) < red(B)
        if red(C) <= k:
            A = C
        else:
            B = C
    return A if red(A) == k else B


def brute(n, E):
    def rec(V, M):
        if not V:
            yield M
            return
        a = min(V)
        for i, (x, y, _, _) in enumerate(E):
            if a in (x, y) and x in V and y in V:
                yield from rec(V-{x, y}, M | {i})
    return list(rec(set(range(2*n)), set()))


def test():
    rng = Random(61021)
    checks = cuts = 0
    for n in (2, 3, 4, 5):
        for j in range(15):
            P = set(range(n))
            pairs = [(2*i, 2*i+1) for i in P]
            pairs += [p for p in combinations(range(2*n), 2) if rng.random() < .34]
            E = [(u, v, rng.randrange(2), rng.randint(-7, 7)) for u, v in pairs]
            values = [(sum(E[i][2] for i in M), sum(E[i][3] for i in M), M)
                      for M in brute(n, E)]
            for k in range(n+1):
                feasible = [(c, M) for z, c, M in values if z == k]
                B = bracket(n, E, k)
                if B is None:
                    assert not feasible
                else:
                    assert len(B) == n
                    if sum(E[i][2] for i in B) == k:
                        assert sum(E[i][3] for i in B) == min(feasible)[0]
                H = markers(mate_graph(n, E, P), n, k-sum(E[i][2] for i in P), P)
                if n <= 3:
                    # Slow comparison with the two-counter formulation.
                    A = mate_graph(n, E, P)
                    delta = k-sum(E[i][2] for i in P)
                    dom = {}
                    for e in P:
                        dom[e] = set()
                        for f in P:
                            def change(pair, j):
                                return min(2, pair[0]+(j == e)), min(2, pair[1]+(j == f))
                            states = walks(A, n, delta, change, (0, 0))
                            if any(x == 2 for x, y in states) and not any(
                                    x == 2 and y < 2 for x, y in states):
                                dom[e].add(f)
                    assert H == sorted(e for e in P if dom[e] and all(
                        e in dom[f] and e <= f for f in dom[e]))
                for budget in range(len(H)+1):
                    allowed = [c for c, M in feasible if len(set(H)-M) <= budget]
                    got = solve(n, E, P, k, budget, H=H)
                    assert (got[0] if got else None) == min(allowed, default=None)
                    checks += 1
                    cuts += budget < len(H)
    print(checks, "cost comparisons,", cuts, "truncated budgets")

    # A single directed circuit visits both ends of a matched pair.
    P = {0, 1, 2}
    E = [(0, 1, 0, 0), (2, 3, 0, 0), (4, 5, 0, 0),
         (0, 2, 1, 0), (3, 0, 0, 0), (1, 4, 1, 0), (5, 1, 0, 0)]
    # Two odd triangles use four steps. Add a fixed pair for the length budget.
    P.add(3)
    E.insert(3, (6, 7, 0, 0))
    A = mate_graph(4, E, P)
    assert walks(A, 4, 2, lambda s, j: s, 0)
    assert markers(A, 4, 2, P) == [0]
    assert solve(4, E, P, 2) is None
    print("two odd triangles rejected")

    from annuluspin import graph
    V, E = graph(3, 1)
    E = [(a, b, z, 0) for a, b, z in E]
    P = bracket(V//2, E, 0)
    assert P is not None
    assert markers(mate_graph(V//2, E, P), V//2, 3, P) == []
    assert solve(V//2, E, P, 3, budget=0)[0] == 0
    print("annulus reached with no marked pairs")


if __name__ == "__main__":
    test()
