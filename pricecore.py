"""Small independent checks of pricecore.md. Python >=3.10, no dependencies.

Direct exponential oracles replace the polynomial subroutines.
Run with assertions enabled. The linear examples use GF(2).
"""
from functools import lru_cache
from itertools import combinations, product
from random import Random


def extend(basis, x):
    for y in basis:
        x = min(x, x ^ y)
    if x:
        return tuple(sorted((*basis, x), reverse=True))


def feasible(options, m, k, deleted):
    """Brute force independent representatives, allowing unused suppliers."""
    lists = [row for i, row in enumerate(options) if i not in deleted]
    lists.sort(key=len)

    def rec(i, basis):
        if len(basis) == m+k:
            return True
        if len(lists)-i < m+k-len(basis):
            return False
        for j, v in lists[i]:
            augmented = extend(basis, (1 << (j+k)) | v)
            if augmented and rec(i+1, augmented):
                return True
        return rec(i+1, basis)
    return rec(0, ())


def profiles(options, m, k):
    """Construct the branching tests (5) once, with exact ranks by subset DP."""
    n = len(options)
    masks = range(1 << n)
    rank = []
    big = list(masks)
    for A in masks:
        seen = {j for u, row in enumerate(options) if not (A >> u & 1)
                for j, v in row}
        rank.append(A.bit_count() - m + len(seen))
    for i in range(n):
        for A in masks:
            H = A | (1 << i)
            if rank[H] < rank[A]:
                rank[A], big[A] = rank[H], big[H]
            elif rank[H] == rank[A]:
                big[A] |= big[H]
    if rank[0] < 0:
        return [], lambda X: False
    nodes = {}

    def visit(F):
        if F in nodes:
            return
        A = big[F]
        basis, branch, first = (), set(), {}
        for u, row in enumerate(options):
            if A >> u & 1:
                continue
            for j, v in row:
                w, z = first.setdefault(j, (u, v))
                augmented = extend(basis, z ^ v)
                if augmented:
                    basis = augmented
                    branch.update((u, w))
        nodes[F] = len(basis)
        if rank[F] < n-m:
            for u in branch:
                child = F | (1 << u)
                assert rank[child] > rank[F]
                visit(child)
    visit(0)

    def test(X):
        mask = sum(1 << u for u in set(X))
        return all(rank[F | mask]+d >= len(X)+k for F, d in nodes.items())
    return nodes, test


def random_rows(rng, n, m, k):
    return [[(rng.randrange(m), rng.randrange(1 << k))
             for _ in range(rng.randrange(1, 4))] for _ in range(n)]


def test_rado(rng):
    checks = [0, 0]
    deep = 0
    for _ in range(380):
        m, k, r = rng.randrange(1, 4), rng.randrange(1, 4), rng.randrange(1, 4)
        rows = random_rows(rng, m+k+r, m, k)
        nodes, test = profiles(rows, m, k)
        assert not test([0, 0])
        for size in range(r+1):
            for X in combinations(range(len(rows)), size):
                truth = feasible(rows, m, k, X)
                assert test(X) == truth
                checks[truth] += 1
                if not truth and nodes and nodes[0] == k:
                    ordinary = [[(i, 0) for i, v in row] for row in rows]
                    deep += feasible(ordinary, m, 0, X)
    assert all(checks) and deep
    print("partial/full spare tests no/yes, failures past root", checks, deep)


def cycle_valid(H, n):
    # The nonexposed intervals of an odd cycle must have even length.
    s = sorted(H)
    return bool(s) and all((v-u) % 2 for u, v in zip(s, s[1:]+[s[0]+n]))


def test_plain(rng):
    results = [0, 0]
    for groups in [(5,), (3, 5)]:
        for trial in range(70):
            # A rank-two nontrivial Rado block plus three hits per cycle.
            n = 2+3*len(groups)
            vectors = random_rows(rng, n, 1, 1)
            arcs = [[{u for u in range(n) if rng.randrange(5) == 0}
                     for _ in range(size)] for size in groups]
            def assign(contacts):
                rows = [row[:] for row in vectors]
                for j, domain in enumerate(contacts):
                    for u in domain:
                        rows[u].append((1+j, 0))
                return feasible(rows, 1+len(contacts), 1, ())
            tuples = [[H for H in combinations(range(size), 3) if cycle_valid(H, size)]
                      for size in groups]
            if len(groups) == 1 and trial < 20:
                # Exercise the full tree on the actual shadow construction.
                ports = arcs[0]
                expanded = [row[:] for row in vectors]
                for u in set.union(*ports):
                    expanded[u].append((1, 0))
                for v, domain in enumerate(ports):
                    for u in domain:
                        expanded[u].append((2+v, 0))
                    expanded.append([(2+v, 0)])
                _, query = profiles(expanded, 2+len(ports), 1)
                for x, y in combinations(range(len(ports)), 2):
                    assert query([n+x, n+y]) == assign(
                        [set.union(*ports), ports[x], ports[y]])
            exact = projected = False
            for proposal in product(*tuples):
                exact |= assign([a[v] for a, H in zip(arcs, proposal) for v in H])
                projected |= all(assign([set.union(*a) for a in arcs]+
                                        [a[v] for a, H, omit in zip(arcs, proposal, omissions)
                                         for v in H if v != omit])
                                 for omissions in product(*proposal))
            assert exact == projected
            results[exact] += 1
    assert all(results)
    print("factor-critical simultaneous omissions no/yes", results)


def test_prices(rng):
    # Disjoint tight odd cycles. The first three are positive, negative
    # and neutral. The fourth is a plain factor-critical negative target.
    data = [([2, -2, 2, 0, 0], 1), ([1, -1, 1], 2),
            ([2, -2, 2, 0, 0], 2), ([0, 0, 0], 1),
            ([1], 0), ([0], 0), ([3], 0), ([3], 0), ([4], 0), ([4], 0)]
    a = [sum(p)-z for p, z in data]
    K = sum(a)//2
    assert K == 7
    sign = lambda x: (x > 0)-(x < 0)
    groups, new, old, edges = [], {}, {}, {}
    target = {1, 2, 3}
    for i, (p, z) in enumerate(data):
        g = list(range(len(old), len(old)+len(p)))
        groups.append(g)
        for u, v in zip(g, p):
            old[u] = v-z
            if i in target:
                new[u] = old[u]+K*sign(a[i])
            else:
                new[u] = v+(K-z)*sign(v)
        if z:
            for j, u in enumerate(g):
                edges[u, g[j-1]] = (p[j]+p[j-1])//2
    owner = {u: i for i, g in enumerate(groups) for u in g}
    for i, j in [(0, 1), (2, 5), (3, 4), (6, 7), (8, 9)]:
        edges[groups[i][0], groups[j][0]] = (a[i]+a[j])//2
    ext = [(u, v) for u, v in combinations(old, 2)
           if owner[u] != owner[v] and old[u]+old[v] >= 0]
    for u, v in ext:
        assert new[u]+new[v] >= 2*((old[u]+old[v])//2)
    levels = {i: -a[i]-K*sign(a[i]) for i in target}
    ordinary = [new[u] for u in new if owner[u] not in target]
    B = sum(ordinary)-sum(levels.values())
    D = {i: sum((p >= i)-(p <= -i) for p in ordinary) -
         sum(j >= i for j in levels.values()) for i in range(1, 15)}
    assert sum(D.values()) == B <= 2*K+6*K*K and min(D.values()) >= 0

    def walk(V, chosen):
        if not V:
            yield chosen
            return
        u = min(V, key=lambda x: len(adj[x] & V))
        for v in sorted(adj[u] & V):
            yield from walk(V-{u, v}, chosen+[(u, v)])

    seen, best, checks = set(), -1, 0
    for _ in range(24):
        E = edges.copy()
        for u, v in rng.sample(ext, 27):
            E.setdefault((u, v), rng.randrange(1+(old[u]+old[v])//2))
        adj = {v: set() for v in old}
        for u, v in E:
            adj[u].add(v)
            adj[v].add(u)
        direct = set()
        for M in walk(set(old), []):
            cost = sum(E.get((u, v), E.get((v, u))) for u, v in M)
            direct.add(cost)
            best = max(best, cost)
            deg = {i: 0 for i in target}
            total = 0
            for u, v in M:
                if owner[u] == owner[v] and owner[u] in target:
                    continue
                prices = []
                for x in (u, v):
                    i = owner[x]
                    if i in target:
                        deg[i] += 1
                        prices.append(-levels[i])
                    else:
                        prices.append(new[x])
                h = sum(prices)
                assert h >= 2*E.get((u, v), E.get((v, u)))
                if h:
                    assert all(D[p if p > 0 else 1-p] > 0 for p in prices if p)
                total += h
            assert total+sum((deg[i]-1)*levels[i] for i in target) == B
            seen.add(tuple(deg[i] for i in sorted(target)))
        # Independently cover ordinary vertices in descending price order.
        # Positive supplies can contact target ports. Contacts are resolved
        # only when the target is due. This uses named sets, not profiles.
        def weight(u, v):
            return E.get((u, v), E.get((v, u)))

        @lru_cache(None)
        def inside(S):
            if not S:
                return {0}
            u = min(S)
            return {weight(u, v)+c for v in adj[u] & S
                    for c in inside(S-{u, v})}

        @lru_cache(None)
        def levels_dp(R, ports):
            if not R or max(map(new.get, R)) <= 0:
                assert all(new[v] <= 0 for v in R)
                if any(new[v] < 0 for v in R):
                    return set()
                # The remaining zero-price ordinary vertices may reach
                # only maximal-price ports of neutral targets.
                return inside(R | ports)
            u = max(R, key=new.get)
            return {weight(u, v)+c for v in adj[u] & (R | ports)
                    for c in levels_dp(R-{u, v}, ports-{v})}

        core = frozenset(u for u in old if owner[u] not in target)
        assert levels_dp(core, frozenset(old)-core) == direct
        checks += 1
    assert best == K and len(seen) > 1
    print("separated and direct spectra agree", checks)
    print("price identity, contact patterns", B, sorted(seen))


def test_middle():
    # F on 0..7. Paths between terminals 8..13 toggle independently.
    F = {(0, 1), (2, 3), (4, 5), (6, 7)}
    paths = [[8, 0, 1, 2, 3, 9], [10, 4, 5, 11], [12, 6, 7, 13]]
    for bits in product((0, 1), repeat=3):
        M, exposed = F.copy(), set(range(8))
        for use, path in zip(bits, paths):
            if use:
                M.symmetric_difference_update(zip(path, path[1:]))
                exposed.update(path)
        assert sorted(x for edge in M for x in edge) == sorted(exposed)
    print("middle path subsets", 8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    rng = Random(20261216)
    test_rado(rng)
    test_plain(rng)
    test_prices(rng)
    test_middle()
