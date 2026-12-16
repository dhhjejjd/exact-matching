"""Independent finite checks for annuluspin.md. Python 3.10+, NetworkX 3.x."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from random import Random

import networkx as nx


def arcs(n, w):
    """Labels are numbered hn+i, h = 0,...,w. Yield row, column, cost."""
    assert n % 6 == 3 and w >= 1
    for h in range(w+1):
        for i in range(n):
            a = h*n+i
            yield a, a, 0
            yield a, h*n+(i+(-1 if h else 1)) % n, 3 if h else 1
            if i % 3 == 0 and h:
                yield a, a-n, 0
            if i % 3 == 2 and h < w:
                yield a, a+n, 0


def graph(n, w):
    """Return expanded red-blue edges in increasing row-to-column path order."""
    N = n*(w+1)
    fresh = 2*N
    E = []
    for a, b, cost in arcs(n, w):
        path = [a]
        if cost == 3:
            path += list(range(fresh, fresh+4))
            fresh += 4
        path.append(N+b)
        E.extend((u, v, int(cost > 0 and j % 2 == 0))
                 for j, (u, v) in enumerate(zip(path, path[1:])))
    assert fresh == 2*n*(3*w+1)
    return fresh, E


def check_shape(n, w):
    V, E = graph(n, w)
    G = nx.Graph()
    G.add_edges_from((a, b) for a, b, _ in E)
    assert len(G) == V and G.size() == len(E)
    assert nx.is_bipartite(G) and nx.is_connected(G) and nx.check_planarity(G)[0]
    assert max(dict(G.degree()).values()) <= 3
    red = [u for a, b, z in E if z for u in (a, b)]
    assert sorted(red) == list(range(V))


def enumerate_pm(V, E):
    """Branch directly on the expanded unweighted graph, independently of tiles."""
    adj = [[] for _ in range(V)]
    for j, (a, b, z) in enumerate(E):
        adj[a].append((b, j))
        adj[b].append((a, j))

    def visit(free, M):
        if not free:
            yield M
            return
        u = min(free, key=lambda i: sum(v in free for v, _ in adj[i]))
        for v, j in adj[u]:
            if v in free:
                yield from visit(free-{u, v}, M | {j})
    return list(visit(set(range(V)), set()))


def tiny(n, w):
    check_shape(n, w)
    V, E = graph(n, w)
    F = enumerate_pm(V, E)
    assert set.union(*F) == set(range(len(E)))
    costs = [sum(E[j][2] for j in M) for M in F]
    assert min(costs) == 0 and min(x for x in costs if x % 2) == n
    assert costs.count(n) == 1
    D = 0
    for i, j in combinations(range(len(F)), 2):
        G = nx.Graph()
        G.add_edges_from(E[l][:2] for l in F[i] ^ F[j])
        if nx.is_connected(G):
            D = max(D, abs(costs[i]-costs[j]))
    assert D == max(3*n, 4*n-4)
    print("tiny", n, w, "vertices", V, "full spectrum", sorted(Counter(costs).items()), "D", D)


def record(n, a):
    """A required edge of Y. Record tile(s) and blocked depth, if any."""
    h, i = divmod(a, n)
    return (i//3, i//3 if h else ((i+1) % n)//3, h)


def intervals(q, dirty):
    """Half-open tile intervals, unwrapped once after choosing the cut."""
    if not dirty:
        return []
    # There are two adjacent clean tiles. Cut between them.
    start = next(i for i in range(q) if i not in dirty and (i-1) % q not in dirty)
    groups = []
    for i in sorted((t-start) % q + start for t in dirty):
        if not groups or i > groups[-1][1]:
            groups.append([i-1, i+2])
        else:
            groups[-1][1] = i+2
    assert groups[0][0] >= start and groups[-1][1] <= start+q
    assert sum(b-a for a, b in groups) <= 3*len(dirty)
    return groups


def evade(n, w, tags, available):
    dirty = {t for a, b, _ in tags for t in (a, b)}
    blocked = {h for _, _, h in tags if h}
    depth = next(h for h in range(1, w+1) if h not in blocked)
    route = {}
    for a, b in intervals(n//3, dirty):
        lo, hi = 3*a, 3*b-1
        path = [i % n for i in range(lo, hi+1)]
        path += [h*n+hi % n for h in range(1, depth+1)]
        path += [depth*n+i % n for i in range(hi-1, lo-1, -1)]
        path += [h*n+lo % n for h in range(depth-1, 0, -1)]
        for x, y in zip(path, path[1:]+path[:1]):
            assert x not in route
            route[x] = y
    # All rows outside these disjoint cycles default to identity.
    assert set(route) == set(route.values())
    cost = sum(available[e] for e in route.items())
    assert cost % 2 == 0 and cost <= 72*len(tags) and cost < n
    for a, b, h in tags:
        if h:
            assert all(h*n+3*a+j not in route for j in range(3))
        else:
            # Check every top step with this tag, not just one representative.
            for i in range(3*a, 3*a+3):
                if ((i+1) % n)//3 == b:
                    assert route[i] == (i+1) % n
    return cost


def check_pins(k, samples=None):
    n, w = 72*k+3, k+1
    available = {(a, b): z for a, b, z in arcs(n, w)}
    tags = sorted({record(n, a) for a in range((w+1)*n)})
    if samples is None:
        check_shape(n, w)
        cases = (u for r in range(k+1) for u in combinations_with_replacement(tags, r))
    else:
        rng = Random(700+k)
        cases = (rng.choices(tags, k=k) for _ in range(samples))
    stats = Counter(evade(n, w, u, available) for u in cases)
    print("k", k, "tested", sum(stats.values()), "max replacement cost", max(stats), "odd optimum", n)


if __name__ == "__main__":
    for pair in [(3, 1), (3, 2), (9, 1), (9, 2)]:
        tiny(*pair)
    check_pins(1)
    check_pins(2)
    check_pins(7, 1000)
    check_pins(23, 1000)
