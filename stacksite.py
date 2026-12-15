"""Finite checks for stacksite.md. Run with Python 3.10+ and assertions.
Uses the finite-field helpers in skewsite.py. No solver or field search.
"""
from itertools import combinations, product
from random import Random

from skewsite import P, zeros, transpose, mul, inv, add, rank, join, pf, sub


def edge(A, i, j, x):
    A[i][j] = (A[i][j]+x) % P
    A[j][i] = (A[j][i]-x) % P


def unit(n, j):
    return [int(i == j) for i in range(n)]


def nonzero(rng):
    return rng.randrange(1, P)


def make_stack(depth, rng):
    """Leaf has three ordinary markers, upper layers have four and
    one recursive marker. Every layer has a pair duty at 1,2.
    """
    levels = []
    for i in range(depth):
        m = 4 if i else 3
        n = m+1+int(i > 0)
        ordinary = []
        for j in range(m):
            row = {0: nonzero(rng), j+1: nonzero(rng)}
            for u in range(n):
                if u not in row and rng.randrange(7) == 0:
                    row[u] = nonzero(rng)
            ordinary.append((row, nonzero(rng)))
        Y = {}
        if i:
            last = levels[-1][0]
            # Child's witnessed spare pair is 0,3 at the leaf,
            # 3,4 afterwards.
            Y[0, 0 if i == 1 else 4] = nonzero(rng)
            Y[n-1, 3] = nonzero(rng)
            for u, v in product(range(n), range(last)):
                if (u, v) not in Y and rng.randrange(5) == 0:
                    Y[u, v] = nonzero(rng)
        levels.append((n, ordinary, Y, nonzero(rng)))
    return levels


def quotient(levels, lam=1):
    """Return port columns as rows, alternating form and hidden rows.
    Here scaling is done at raw incidence level, not at output.
    """
    child = None
    hidden = []
    for n, ordinary, Y, gamma in levels:
        m = len(ordinary)
        size = n+m+(len(child)-1 if child else 0)
        A = zeros(n-1, size)
        W = zeros(size, size)
        for j, (row, t) in enumerate(ordinary):
            for u, c in row.items():
                A[j][u] = c
            A[j][n+j] = t
        if child:
            # Child slot is the final marker. Scale that coordinate
            # by 1/lam after scaling lower skew entries and Y by lam.
            for k in range(1, len(child)):
                A[-1][n+m+k-1] = child[0][k]*pow(lam, -1, P) % P
                for j in range(1, len(child)):
                    W[n+m+k-1][n+m+j-1] = child[k][j]
            for (u, v), c in Y.items():
                A[-1][u] = (A[-1][u]-c*ports[v][0]) % P
                for j, b in enumerate(ports[v][1:]):
                    edge(W, u, n+m+j, lam*c*b)

        M = [row[1:n] for row in A]
        if rank(M) != n-1:
            return
        D = mul(inv(M), [[row[0]]+row[n:] for row in A])
        if any(not row[0] for row in D):
            return
        d = 1+size-n
        name = [unit(d, 0)]+[[-v % P for v in row] for row in D]
        name.extend(unit(d, i) for i in range(1, d))
        assert not any(map(any, mul(A, name)))
        g = [(x*pow(D[0][0], -1, P)-y*pow(D[1][0], -1, P)) % P
             for x, y in zip(D[0], D[1])]
        assert g[0] == 0
        if not any(g):
            return
        hidden.append(g)
        pivot = next(j for j, x in enumerate(g) if x)
        # Eliminate pivot tail by the relation g, then add duty index.
        Q = [unit(d-1, j-int(j > pivot)) for j in range(d)]
        Q[pivot] = [(-x*pow(g[pivot], -1, P)) % P
                    for j, x in enumerate(g) if j != pivot]
        assert not any(mul([g], Q)[0])
        image = [r+[0] for r in mul(name, Q)]
        ports = image[:n]
        child = mul(mul(transpose(image), W), image)
        for j, b in enumerate(ports[1]):
            edge(child, d-1, j, gamma*lam*b)
    return ports, child, hidden


def explicit_graph(levels, copies, selected, recipients):
    """Decode literal assignments, no quotient or field information."""
    adj = {}

    def node(x):
        adj.setdefault(x, set())
        return x

    def connect(x, y):
        adj[node(x)].add(node(y))
        adj[node(y)].add(node(x))

    for i in range(copies):
        for j, (n, ordinary, Y, _) in enumerate(levels):
            for u in range(n):
                node((i, j, 'U', u))
            for k, (row, _) in enumerate(ordinary):
                mark = i, j, 'V', k
                for u in row:
                    connect(mark, (i, j, 'U', u))
                connect(mark, ('T', j, k))
            for u, v in Y:
                connect((i, j, 'U', u), (i, j-1, 'U', v))

    used = [(i, len(levels)-1, 'U', u) for i, u in selected]
    used.extend((i, j, 'U', u) for j, i in enumerate(recipients)
                for u in (1, 2))
    if len(used) != len(set(used)):
        return False

    def covers(left):
        if not left:
            return True
        x = min(left, key=lambda v: len(adj[v] & left))
        return any(covers(left-{x, y}) for y in adj[x] & left)
    return covers(set(adj)-set(used))


def value(ports, W, selected, scales):
    k = len(W)-1
    c = len(scales)
    A = zeros(c+k, c+k)
    for i, lam in enumerate(scales):
        idx = [i]+list(range(c, c+k))
        for a, u in enumerate(idx):
            for b, v in enumerate(idx):
                A[u][v] = (A[u][v]+lam*W[a][b]) % P
    columns = [[ports[u][0]*b for b in unit(c, i)]+ports[u][1:]
               for i, u in selected]
    M = join(A, transpose(columns), zeros(len(selected), len(selected)))
    nonsingular = rank(M) == len(M)
    # All leaf columns must hit their name rows. Pivot them first
    # to keep the independent recursive Pfaffian test small.
    left = list(range(len(M)))
    value = 1
    for _ in selected:
        a = left[-1]
        pos = next((j for j, b in enumerate(left) if M[a][b]), None)
        if pos is None:
            assert not nonsingular
            return 0
        b = left[pos]
        t = M[b][a]
        value = value*(-1)**pos*t % P
        left.pop()
        left.pop(pos)
        for j, u in enumerate(left):
            for v in left[j+1:]:
                edge(M, u, v, (M[b][v]*M[a][u]-M[b][u]*M[a][v])*pow(t, -1, P))
    out = value*pf(sub(M, left, left)) % P
    assert bool(out) == nonsingular
    return out


def tests():
    rng = Random(40157)
    stats = [0, 0, 0, 0]
    for depth in [1, 2, 3]:
        for _ in range(4):
            while True:
                levels = make_stack(depth, rng)
                result = quotient(levels)
                if result:
                    break
            ports, W, H = result
            lam = nonzero(rng)
            bp, bw, bh = quotient(levels, lam)
            assert (bp, bh) == (ports, H)
            assert bw == add(zeros(len(W), len(W)), W, lam)
            copies = 2
            witness = [(0, 0 if depth == 1 else 4), (0, 3), (1, 0)]
            assert value(ports, W, witness, [1, 0])
            stats[0] += 1
            for subset in combinations(product(range(copies), range(len(ports))), 3):
                passing = any(value(ports, W, subset, [1, x])
                              for x in (1, 2, 5))
                truth = any(explicit_graph(levels, copies, subset, duties)
                            for duties in product(range(copies), repeat=depth))
                assert not passing or truth, (depth, subset)
                stats[1] += 1
                stats[2] += passing
                stats[3] += truth and not passing
    print("scalings and intended witnesses, tests, passed, support-only", stats)
    assert stats[2] and stats[3]


if __name__ == '__main__':
    tests()
