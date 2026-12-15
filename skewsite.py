"""Local checks for skewsite.md. Python >=3.10, no external dependencies.

Finite arithmetic, with independent Pfaffian expansion and a support oracle.
Small examples only. Enable assertions.
"""
from itertools import combinations, product
from random import Random

P = 1009


def zeros(n, m):
    return [[0]*m for _ in range(n)]


def transpose(A):
    return [list(r) for r in zip(*A)]


def mul(A, B):
    return [[sum(x*y for x, y in zip(row, col)) % P
             for col in zip(*B)] for row in A]


def add(A, B, factor=1):
    return [[(x+factor*y) % P for x, y in zip(a, b)] for a, b in zip(A, B)]


def sub(A, I, J):
    return [[A[i][j] for j in J] for i in I]


def reduce_rows(A):
    B = [row[:] for row in A]
    r = 0
    for j in range(len(B[0]) if B else 0):
        i = next((i for i in range(r, len(B)) if B[i][j] % P), None)
        if i is None:
            continue
        B[r], B[i] = B[i], B[r]
        c = pow(B[r][j], -1, P)
        B[r] = [v*c % P for v in B[r]]
        for i in range(len(B)):
            if i != r and B[i][j]:
                t = B[i][j]
                B[i] = [(a-t*b) % P for a, b in zip(B[i], B[r])]
        r += 1
    return B, r


def rank(A):
    return reduce_rows(A)[1]


def inv(A):
    n = len(A)
    B, _ = reduce_rows([row+[int(i == j) for j in range(n)]
                        for i, row in enumerate(A)])
    assert all(B[i][j] == (i == j) for i in range(n) for j in range(n))
    return [row[n:] for row in B]


def put(A, i, j, v):
    A[i][j], A[j][i] = v % P, -v % P


def join(A, B, D):
    return [a+b for a, b in zip(A, B)] + [
        [(-x) % P for x in row]+d for row, d in zip(transpose(B), D)]


def pf(A):
    if not A:
        return 1
    if len(A) % 2:
        return 0
    val = 0
    for i, a in enumerate(A[0]):
        if a:
            J = [j for j in range(1, len(A)) if j != i]
            val += (-1)**(i+1)*a*pf(sub(A, J, J))
    return val % P


def cycle(n):
    C = zeros(n, n)
    for j in range(n):
        put(C, j, (j+1) % n, 1)
    return C


def correction(C, Y):
    I = range(1, len(C))
    return mul(transpose(Y[1:]), mul(inv(sub(C, I, I)), Y[1:]))


def check_blocks():
    counts = [0, 0]
    for n in (5, 7, 9):
        C = cycle(n)
        for r in range(1, n+1, 2):
            for H in combinations(range(n), r):
                # Each name has just one incidence. Summing Y gives the marker.
                Y = [[int(v == u) for u in H] for v in range(n)]
                S = correction(C, Y)
                reduced = join([[0]], [[1]*r], S)
                direct = join(C, Y, zeros(r, r))
                ok = all((v-u) % 2 for u, v in zip(H, H[1:]+(H[0]+n,)))
                assert bool(pf(direct)) == bool(pf(reduced)) == ok
                counts[ok] += 1
    assert all(counts)
    print("odd block singular/nonsingular", counts)


def check_nonreceiver():
    # At the payer both U names pay one red pair. At the other
    # site a singleton U is consumed by the exterior. Three T
    # columns remain. Each block has marker [1,1 | 1,1,1], so
    # the common duty relation kills T_0+T_1+T_2. In the quotient
    # the only remaining coordinates after the selected U columns
    # are the two free T coordinates. Compute both possible terms.
    C = cycle(5)
    raw = [[int(i == j) for j in range(3)] for i in range(5)]
    kernel = [[1, 0], [0, 1], [-1, -1]]
    image = mul(raw, kernel)
    Z = correction(C, image)
    assert pf(Z)
    # With identical T incidences there really can be cancellation.
    # Check it against the uneliminated two-block skew system.
    for u, v in product((1, 2, 4), (1, 3, P-1)):
        A = zeros(14, 14)  # two cycles + one remaining U + three T
        for start, scale in ((0, u), (5, v)):
            for i in range(5):
                put(A, start+i, start+(i+1) % 5, pow(scale, -1, P))
            for j in range(3):
                put(A, start+j, 11+j, 1)
        put(A, 9, 10, 1)
        assert bool(pf(A)) == bool(pf(add(zeros(2, 2), Z, u+v)))
    assert pf(add(Z, Z, P-1)) == 0
    print("nonreceiver constant coefficient", pf(Z), "opposite scales cancel")


def pivot(A, Y):
    # Principal pivot convention [inv, -inv B; C inv, D-C inv B].
    R = [i for i in range(len(A)) if i not in Y]
    H = inv(sub(A, Y, Y))
    B = sub(A, Y, R)
    HB = mul(H, B)
    D = add(sub(A, R, R), mul(transpose(B), HB))
    F = join(H, [[-x % P for x in row] for row in HB], D)
    idx = Y+R
    order = [idx.index(i) for i in range(len(A))]
    return sub(F, order, order)


def test_stars(rng):
    hits = 0
    for m, k in [(4, 2), (8, 3)]:
        n = 4*m+k
        S = zeros(n, n)
        for i in range(3*m):
            put(S, i % m, m+i, 1)
        for _ in range(80):
            A = [row[:] for row in S]
            for j in range(4*m, n):
                for i in range(j):
                    put(A, i, j, rng.randrange(P))
            # Pivot some whole stars and a bounded residual subset.
            Y = [x for i in range(m-1) for x in (i, i+m)]
            S1 = pivot(S, Y)
            assert all(sum(bool(x) for x in row) <= 1
                       for i, row in enumerate(S1) if i not in Y[1::2]+[m-1])
            Z = rng.sample([i for i in range(4*m) if i not in Y], k)+list(range(4*m, n))
            if rank(sub(A, Y+Z, Y+Z)) < len(Y+Z):
                continue
            F = pivot(A, Y+Z)
            assert F == pivot(pivot(A, Y), Z)
            assert rank(add(F, S1, -1)) <= 2*k+3*len(Z)
            hits += 1
    assert hits
    print("star pivot identities", hits)


def test_pencils(rng):
    # Greedy minor-span enrichment on two small symmetric forms.
    # t-minors of A+uB are encoded by evaluations 0..t.
    # This checks the rank-truncation mechanism, not the dimension proof.
    n, limit = 8, 2
    checks = 0
    for _ in range(10):
        def sym():
            a = [[rng.randrange(4) for j in range(n)] for i in range(n)]
            return add(a, transpose(a))
        A, B = sym(), sym()

        def score(I):
            total = 0
            for t in (1, 2):
                rows = []
                for J, K in product(combinations(I, t), repeat=2):
                    def minor(u):
                        a = add(sub(A, J, K), sub(B, J, K), u)
                        return (a[0][0] if t == 1 else
                                (a[0][0]*a[1][1]-a[0][1]*a[1][0]) % P)
                    rows.append([minor(u) for u in range(t+1)])
                total += rank(rows)
            return total
        I = ()
        while True:
            val = score(I)
            more = next((J for t in (1, 2) for J in combinations(sorted(set(range(n))-set(I)), t)
                         if score(I+J) > val), None)
            if more is None:
                break
            I += more
        for u in range(25):
            G = add(A, B, u)
            assert min(limit, rank(G)) == min(limit, rank(sub(G, I, I)))
            checks += 1
    print("truncated rank comparisons", checks)


def test_components(rng):
    # Compute the Gallai-Edmonds partition via the definition on tiny graphs.
    from functools import lru_cache

    def components(V, E):
        left = set(V)
        while left:
            S = {left.pop()}
            while True:
                nxt = {u for u in left if any(tuple(sorted((u, v))) in E for v in S)}
                if not nxt:
                    break
                S.update(nxt)
                left -= nxt
            yield frozenset(S)

    checked = positive = zero = 0
    for _ in range(300):
        n = 10
        H = frozenset(rng.sample(range(n), 2))
        rest = frozenset(range(n))-H
        E = {e for e in combinations(range(n), 2) if rng.randrange(3) == 0}
        red = {e for e in E if rng.randrange(5) == 0}
        inside = {e for e in red if H.isdisjoint(e)}
        U = frozenset(u for e in inside for u in e)
        blue = {e for e in E-red if H.isdisjoint(e)}
        def adj(u, v):
            return tuple(sorted((u, v))) in blue

        @lru_cache(None)
        def nu(S):
            if not S:
                return 0
            u = min(S)
            return max([nu(S-{u})]+[1+nu(S-{u, v}) for v in S if adj(u, v)])

        Z = rest-U
        D = {u for u in Z if nu(Z-{u}) == nu(Z)}
        A = {u for u in Z-D if any(adj(u, v) for v in D)}
        blocks = list(components(D, blue))
        assert len(blocks)-len(A) == len(Z)-2*nu(Z)
        assert all(all(2*nu(B-{v}) == len(B)-1 for v in B) for B in blocks)
        marker = {n+i: B for i, B in enumerate(blocks)}
        Pset = U | A
        aux = inside | {(u, m) for m, B in marker.items() for u in Pset
                        if any(adj(u, v) for v in B)}
        parts = list(components(Pset | set(marker), aux))
        deltas = [len(S & Pset)-len(S-Pset) for S in parts]
        g = sum(max(0, d-1) for d in deltas)

        def walk(S, M):
            if not S:
                yield M
                return
            u = min(S)
            for v in S:
                if (u, v) in E:
                    yield from walk(S-{u, v}, M | {(u, v)})
        for M in walk(frozenset(range(n)), set()):
            checked += 1
            paid = M & inside
            positive += bool(paid)
            zero += g == 0
            assert len(paid) <= len(H)+g
            for S, delta in zip(parts, deltas):
                vertices = set().union(*(marker[m] for m in S-Pset))
                hits = sum(bool(H.intersection(e)) and bool(vertices.intersection(e))
                           for e in M)
                r = sum(set(e) <= S for e in paid)
                assert 2*r <= delta+hits
    assert checked and positive and zero
    print("automatic site budgets, paid, zero excess", checked, positive, zero)


def test_zero_tail():
    # u0's column is supported only on the first marker. A second
    # positive q cannot be the baseline singleton. Its R row is nonzero.
    M = [[1, 0], [0, 1]]
    a0 = [[2], [0]]
    D = [[5, 3], [4, 7]]
    L = [inv(M)[1]]
    assert mul(L, a0) == [[0]] and mul(L, M) == [[0, 1]]
    G = mul(L, D)
    assert G == [[4, 7]]
    assert rank(G+[D[0]]) == 2
    print("pure tail duty OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    rng = Random(168)
    check_blocks()
    check_nonreceiver()
    test_stars(rng)
    test_pencils(rng)
    test_components(rng)
    test_zero_tail()
