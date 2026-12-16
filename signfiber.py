"""Realized-target tests. Standard library, Python 3.10+, assertions enabled."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, prod

PERMS = tuple(permutations(range(3)))


def parity(p):
    return (-1)**sum(a > b for a, b in combinations(p, 2))


def local(s):
    return tuple(parity(p)*prod(s[3*i+j] for i, j in enumerate(p)) for p in PERMS)


def signatures():
    all_signs = {}
    pairs = tuple(combinations(range(6), 2))
    counts = Counter()
    for s in product((-1, 1), repeat=9):
        a = local(s)
        assert prod(a) == -1
        counts[sum(a[i] != a[j] for i, j in pairs)] += 1
        if a.count(-1) == 1:
            all_signs[a.index(-1)] = s
    assert counts == {5: 192, 9: 320} and len(all_signs) == 6
    for i, j in pairs:
        # Deleting everything off the union leaves just this pair.
        assert [k for k, p in enumerate(PERMS)
                if all(p[r] in (PERMS[i][r], PERMS[j][r]) for r in range(3))] == [i, j]
    print("512 signings, opposite pairs", counts)
    return all_signs


def graph(m, signs, bad, extra=None):
    """Build ports in vertex order. p, q first, then L0,L1,L2,R0,R1,R2 per board."""
    old = [(0, 1, 0, 1)]
    for i in range(m):
        l = 2+6*i
        r = l+3
        u = signs[bad[i]]
        old += [(0, r, 0, 1), (1, l, 0, u[0])]
        for a, b in product(range(3), repeat=2):
            for red in range(1+(a == 1)):
                old.append((l+a, r+b, red, u[3*a+b]))
    vertices = 2+6*m
    if extra is not None:
        old = [(a, b, 0, s) for a, b, z, s in old]
        extra_n, edges = extra
        old.extend((a+vertices, b+vertices, z, 1) for a, b, z in edges)
        a, b, z = edges[0]
        old.extend([(0, vertices+b, z, 1), (1, vertices+a, 0, 1)])
        vertices += extra_n
    n = 0
    new = []
    ports = {}
    for v in range(vertices):
        inc = [i for i, (a, b, _, _) in enumerate(old) if v in (a, b)]
        for j, i in enumerate(inc):
            ports[i, v] = n+2*j
        size = 2*len(inc)-1
        new += [(a, a+1, 0, 1) for a in range(n, n+size-1)]
        n += size
    new += [(ports[i, a], ports[i, b], z, s) for i, (a, b, z, s) in enumerate(old)]
    if extra is None:
        assert n == 50*m+2
    assert len({(a, b) for a, b, _, _ in new}) == len(new)
    redpts = [v for a, b, z, _ in new if z for v in (a, b)]
    assert len(set(redpts)) == len(redpts)
    assert not any(a in redpts and b in redpts and not z for a, b, z, _ in new)
    return n, new


def enumerate_pm(n, edges):
    adj = [[] for _ in range(n)]
    for i, (a, b, z, s) in enumerate(edges):
        adj[a].append((b, i))
        adj[b].append((a, i))
    assert max(map(len, adj)) <= 3

    def visit(free, chosen, red, sign):
        if not free:
            yield frozenset(chosen), red, sign
            return
        a = min(free, key=lambda v: sum(b in free for b, _ in adj[v]))
        for b, i in adj[a]:
            if b not in free:
                continue
            l, r, z, s = edges[i]
            # The parity of endpoints still strictly inside (l,r) counts
            # later crossings modulo two, independently of branching order.
            t = (-1)**sum(l < v < r for v in free)
            yield from visit(free-{a, b}, chosen+[i], red+z, sign*s*t)
    yield from visit(set(range(n)), [], 0, 1)


def check(m, signs):
    bad = [next(i for i, p in enumerate(PERMS) if p[0])] * m
    n, E = graph(m, signs, bad)
    rows = list(enumerate_pm(n, E))
    unsigned = Counter(k for _, k, s in rows)
    signed = Counter()
    for _, k, s in rows:
        signed[k] += s
    for k in range(m+1):
        assert unsigned[k] == comb(m, k)*(6**m+m*2*6**(m-1))
        assert signed[k] == (-1)**m*comb(m, k)*(4**m+m*2*4**(m-1))
    target = [M for M, k, _ in rows if k == m//2]
    assert set.union(*map(set, target)) == set(range(len(E)))
    assert not set.intersection(*map(set, target))
    print(m, "boards,", n, "vertices, raw totals", dict(unsigned), "signed", dict(signed))
    if m == 2:
        # Isolate one term and also evaluate the unweighted signed Pfaffian.
        from signhit import pfaffian
        from moveprice import digit
        for seed in range(101):
            costs = digit(len(E), seed, 101)
            sums = [sum(costs[i] for i in M) for M in target]
            if sums.count(min(sums)) == 1:
                break
        else:
            raise AssertionError("small test prime failed")
        # Direct exact coefficient verification with signed enumeration.
        c = Counter()
        for M, k, s in rows:
            if k == 1:
                c[sum(costs[i] for i in M)] += s
        assert abs(c[min(sums)]) == 1
        for z in (-1, 0, 1, 2):
            A = [[0]*n for _ in range(n)]
            for a, b, red, s in E:
                A[a][b] = s*z**red
            assert pfaffian(A) == sum(s*z**k for _, k, s in rows)
        # Average over all 36 choices of the exceptional permutations.
        accum = Counter()
        for pair in product(range(6), repeat=2):
            _, edges = graph(m, signs, pair)
            for M, k, s in rows:
                accum[M] += s*prod(edges[i][3]*E[i][3] for i in M)
        assert len(accum) == len(rows) and set(accum.values()) == {16}


def test_padding(signs):
    m = 2
    for red in (0, 1):
        inp = (4, [(0, 2, red), (0, 3, 1), (1, 2, 0), (1, 3, 1)])
        n, E = graph(m, signs, [0]*m, inp)
        got = Counter(k for _, k, _ in enumerate_pm(n, E))
        want = Counter()
        for M, k, _ in enumerate_pm(4, [(a, b, z, 1) for a, b, z in inp[1]]):
            want[k] += 12**m + m*4*12**(m-1) + int(0 in M)*12**m
        assert got == want
        print("padded counts, arm bit", red, dict(got))


if __name__ == "__main__":
    signs = signatures()
    test_padding(signs)
    for m in (2, 3):
        check(m, signs)
