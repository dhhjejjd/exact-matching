"""Finite checks of transferpool.md, standard Python 3.10+ with assertions.

The pool tests compare two independent finite predicates. They do
not implement the full parameterized reduction.
"""
from functools import lru_cache
from itertools import combinations, product
from random import Random


def fill(domains):
    """Bipartite matching by augmentations, colors encoded as bits."""
    matched = {}

    def extend(i, seen):
        choices = domains[i]
        while choices:
            v = choices & -choices
            choices ^= v
            if v in seen:
                continue
            seen.add(v)
            if v not in matched or extend(matched[v], seen):
                matched[v] = i
                return True
        return False
    return all(extend(i, set()) for i in range(len(domains)))


def assigned_masks(domains):
    """All sets of colors used injectively by this list of slots."""
    sets = {0}
    for D in domains:
        nxt = set()
        for M in sets:
            bits = D & ~M
            while bits:
                v = bits & -bits
                bits ^= v
                nxt.add(M | v)
        sets = nxt
    return sets


def compare(pools, singles, n):
    A, B, ordinary, replacements, transfers = [], [], [], [], []
    for i, (proposals, inactive, extras, mobile) in enumerate(pools):
        e = mobile
        for mask in proposals+extras:
            e |= mask
        markers = inactive+[e]
        dummy = 1 << (n+i)
        A.append([markers+proposals[:j]+proposals[j+1:]
                  for j in range(len(proposals))])
        B.append([m | dummy for m in markers]+proposals)
        base = proposals+inactive
        ordinary.append(assigned_masks(base))
        variants = [assigned_masks(base[:j]+[mask]+base[j+1:])
                    for j, mask in enumerate(extras+[mobile]*len(inactive))]
        replacements.append(set.union(ordinary[-1], *variants[:len(proposals)]))
        transfers.append(set.union(ordinary[-1], *variants))
    passes = all(fill(singles+sum(tests, []))
                 for tests in product(*(a+[b] for a, b in zip(A, B))))

    def realizes(families):
        states = assigned_masks(singles)
        for fam in families:
            states = {x | y for x in states for y in fam if not x & y}
        return (1 << n)-1 in states

    if passes:
        assert realizes(transfers)
        return 1 if realizes(ordinary) else 2 if realizes(replacements) else 3
    # Ordinary proposals always imply all simultaneous tests.
    assert not realizes(ordinary)
    return 0


def test_pools(rng):
    stats = [0]*4
    for _ in range(4000):
        dims = [(rng.randrange(3), rng.randrange(3)) for _ in range(rng.randrange(1, 4))]
        outside = rng.randrange(3)
        n = outside+sum(a+b for a, b in dims)

        def masks(count):
            return [sum(1 << j for j in range(n) if rng.randrange(4) == 0)
                    for _ in range(count)]

        pools = [(masks(c), masks(b), masks(c), masks(1)[0]) for c, b in dims]
        stats[compare(pools, masks(outside), n)] += 1
    assert all(stats)
    print("pool tests fail / ordinary / replacement / transfer", stats)


def pair(u, v):
    return min(u, v), max(u, v)


def solver(edges):
    neighbors = {}
    for u, v, w in edges:
        neighbors.setdefault(u, []).append((v, w))
        neighbors.setdefault(v, []).append((u, w))

    @lru_cache(None)
    def spectrum(vertices):
        if not vertices:
            return frozenset([0])
        v = min(vertices, key=lambda x: len(neighbors.get(x, ())))
        return frozenset(w+c for u, w in neighbors.get(v, ()) if u in vertices
                         for c in spectrum(vertices-{v, u}))
    return spectrum


def test_exterior():
    # Positives a,a',b,b',c,c', then private negatives, then bridges.
    edges = []
    exterior = []
    for k in [0, 11]:
        E = [(k+u, k+6+u//2, 0) for u in range(6)]
        E += [(k+u, k+9+j, 0) for j in [0, 1] for u in range(2*j, 2*j+4)]
        E += [(k+u, k+v, 1) for u, v in combinations(range(6), 2)]
        local = solver(E)
        for u in range(11):
            assert local(frozenset(range(k, k+11))-{k+u}) == {int(u >= 6)}
        edges += E+[(k+9+j, 22+j, 0) for j in [0, 1]]
        exterior.append((k, k+1, 0))
    exterior.extend((x, y, 0) for x, y in combinations([2, 3, 4, 5, 13, 14, 15, 16], 2))
    proposals = [0, 2, 4]
    assert 0 in solver(edges)(frozenset(range(11))-{0, 2, 4} | {22, 23})
    blue = solver(exterior)
    for j, extra in enumerate([3, 1, 1]):
        assert blue(frozenset(proposals[:j]+proposals[j+1:]+[extra, 13])) == {0}
    assert blue(frozenset([0, 1, 2, 4])) == {0}
    got = solver(edges+exterior)(frozenset(range(24)))
    assert got == {1, 2}
    print("varying exterior accepts zero, actual spectrum", sorted(got))
    lifted = []
    n = 24
    for x, y, w in exterior:
        if x//11 == y//11:
            lifted.extend([(x, n, 0), (n, n+1, 0), (n+1, y, 0)])
            n += 2
        else:
            lifted.append((x, y, w))
    assert solver(edges+lifted)(frozenset(range(n))) == got
    print("outside-path realization preserves spectrum on", n, "vertices")


def test_forest(rng):
    # Nested critical triangles. Children have prices +q,-q,+q.
    # A price at the root is the aggregate after subtracting charges.
    sons, leaves, price, charge, d = {}, {}, {}, {}, {}
    mandatory, possible, slack = {}, {}, {}
    counter = 0

    def put(a, z=0, children=None):
        nonlocal counter
        i = counter
        counter += 1
        price[i], charge[i] = a, z
        if children is None:
            sons[i], leaves[i], d[i] = [], {i}, {i: a}
            return i
        sons[i] = list(children)
        leaves[i] = set().union(*(leaves[j] for j in children))
        assert sum(price[j] for j in children) == a+z
        d[i] = {u: v-z for j in children for u, v in d[j].items()}
        for j, k in combinations(children, 2):
            for u, v in product(leaves[j], leaves[k]):
                s = d[j][u]+d[k][v]
                if s >= 0:
                    possible[pair(u, v)] = s
            if z:
                u, v = max(d[j], key=d[j].get), max(d[k], key=d[k].get)
                e = pair(u, v)
                assert possible[e] % 2 == 0
                mandatory[e] = possible[e]//2
        return i

    def triangle(a, z):
        q = a+z
        return put(a, z, [put(q), put(-q), put(q)])

    left = put(2, 1, [triangle(3, 1), triangle(-3, 4), put(3)])
    right = put(-2, 3, [triangle(1, 1), put(-1), put(1)])
    K = 10
    h1, h2 = put(K), put(K)
    root = put(2*K, 0, [left, right, h1, h2])
    mandatory[pair(h1, h2)] = K
    mandatory[pair(max(d[left], key=d[left].get), max(d[right], key=d[right].get))] = 0
    nodes = [v for v in sons if charge[v]]
    counts = [0, 0, 0]
    nested = 0
    for _ in range(15):
        E = mandatory.copy()
        for e in rng.sample(sorted(possible.keys()-E.keys()), 21):
            E[e] = rng.randrange(1+possible[e]//2)
        slack = {e: possible[e]-2*w for e, w in E.items()}  # doubled
        adj = {u: set() for u in leaves[root]}
        for u, v in E:
            adj[u].add(v)
            adj[v].add(u)

        def walk(V, M):
            if not V:
                yield M
                return
            u = min(V, key=lambda x: len(adj[x] & V))
            for v in adj[u] & V:
                yield from walk(V-{u, v}, M+[pair(u, v)])
        best = 0
        for M in walk(leaves[root], []):
            contacts = {v: [x for e in M if len(leaves[v].intersection(e)) == 1
                            for x in e if x in leaves[v]] for v in nodes}
            excess = {v: (len(contacts[v])-1)//2 for v in nodes}
            cost = sum(E[e] for e in M)
            best = max(best, cost)
            assert 2*K == 2*cost+sum(slack[e] for e in M)+2*sum(
                charge[v]*excess[v] for v in nodes)
            counts[0] += 1
            nested += any(excess[v] and excess[u] for v in nodes
                          for u in nodes if leaves[u] < leaves[v])
            for v in nodes:
                H = leaves[v]
                L = sum(price[v]-d[v][x] for x in contacts[v])-2*(price[v]+charge[v])*excess[v]
                rho = sum(2*E[e]+slack[e] for e in M if H.issuperset(e))
                rho += 2*sum(charge[u]*excess[u] for u in nodes if leaves[u] < H)
                assert L == rho and 0 <= L <= 2*K
                counts[1] += 1
        assert best == K

        # Exhaust open/contract flags, checking every endpoint at each boundary.
        def exposed(v, D, mask):
            if not sons[v] or price[v] <= 0 or v not in mask:
                shift = D*((price[v] > 0)-(price[v] < 0))
                return {u: a+shift for u, a in d[v].items()}
            return {u: a for w in sons[v] for u, a in exposed(w, D-charge[v], mask).items()}
        for size in range(len(nodes)+1):
            for mask in combinations(nodes, size):
                for v in nodes+[root]:
                    for j, k in combinations(sons[v], 2):
                        A, B = exposed(j, K+1, mask), exposed(k, K+1, mask)
                        for u, x in A.items():
                            for t, y in B.items():
                                if pair(u, t) in E:
                                    assert x+y >= 2*E[pair(u, t)]
                                    counts[2] += 1
    assert nested
    print("global/local price checks, shifted edges", counts, "nested excess", nested)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    rng = Random(210)
    test_pools(rng)
    test_exterior()
    test_forest(rng)
