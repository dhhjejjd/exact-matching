"""Finite checks of longrelation.md. Python >=3.10, assertions enabled."""
from collections import Counter
from itertools import combinations
from math import gcd
from random import Random

p = 1000000007


def zero(n):
    return [[0]*n for _ in range(n)]


def put(C, i, j, a):
    C[i][j], C[j][i] = a % p, -a % p


def eliminate(A):
    B, r = [a[:] for a in A], 0
    for k in range(len(B[0])):
        i = next((i for i in range(r, len(B)) if B[i][k]), None)
        if i is None:
            continue
        B[i], B[r] = B[r], B[i]
        z = pow(B[r][k], -1, p)
        B[r] = [x*z % p for x in B[r]]
        for j in range(len(B)):
            if j != r and B[j][k]:
                t = B[j][k]
                B[j] = [(x-t*y) % p for x, y in zip(B[j], B[r])]
        r += 1
        if r == len(B):
            break
    return B, r


def inverse(C):
    n = len(C)
    B, _ = eliminate([row+[int(i == j) for j in range(n)]
                      for i, row in enumerate(C)])
    assert all(B[i][j] == int(i == j) for i in range(n) for j in range(n))
    return [r[n:] for r in B]


def edge(a, b):
    return min(a,b), max(a,b)


def walk(z, vertices, mult):
    assert vertices[0] == vertices[-1] and len(vertices) % 2
    for u, v in zip(vertices, vertices[1:]):
        z[edge(u, v)] += mult
        mult = -mult


def triangles(t):
    # 012, then path from 2 to t-3, then last triangle and return.
    assert t >= 5
    z = Counter()
    path = list(range(2, t-2))
    walk(z, [2,0,1]+path+[t-2,t-1]+path[::-1], 1)
    assert sum(x for x in z.values() if x > 0) == t-2
    return [i % 3 for i in range(t)], z


def doubling(n):
    def square(i):
        return [0,3*i-2,3*i-1,3*i]

    def back(i):
        return [0]+square(i)[:0:-1]

    colors, z = [], Counter()
    cycles = [back(1)]+[square(i)*2+back(i+1) for i in range(1,n)]+[square(n)*2]
    for i, seq in enumerate(cycles):
        start = len(colors)
        colors.extend(seq)
        walk(z, list(range(start, len(colors)))+[start], 2**(n-i))
    assert len(colors) == 12*n
    assert sum(x for x in z.values() if x > 0) == 8*(2**n-1)
    return colors, z


def check_kernel(colors, z):
    E = list(z)
    keys = []
    balance = Counter()
    for i, j in E:
        assert colors[i] != colors[j] and z[i,j] != 0
        ids = [i, j, edge(colors[i], colors[j])]
        keys.append(ids)
        for k in ids:
            balance[k] += z[i,j]
    assert not any(balance.values()) and gcd(*z.values()) == 1
    rows = [[int(k in ids) for ids in keys] for k in balance]
    # Integer dependence plus this modular lower bound gives rational rank.
    assert eliminate(rows)[1] == len(E)-1


def sample(colors, z, rng):
    t, k = len(colors), max(colors)+1
    C = zero(2*(t+k))
    Z = zero(t)
    rnd = lambda: rng.randrange(1, p)
    D, S = [rnd() for _ in colors], [rnd() for _ in range(k)]
    Y = [rnd() for _ in colors]
    for i, a in enumerate(colors):
        put(C, i, t+i, D[i])
        put(C, t+i, 2*t+a, Y[i])
    for a in range(k):
        put(C, 2*t+a, 2*t+k+a, S[a])
    for a, b in {edge(colors[i], colors[j]) for i, j in z}:
        put(C, 2*t+k+a, 2*t+k+b, rnd())
    for i, j in combinations(range(t), 2):
        a, b = colors[i], colors[j]
        if (i,j) not in z:
            put(C, t+i, t+j, rnd())
        w = Y[i]*Y[j]*C[2*t+k+a][2*t+k+b]*pow(S[a]*S[b], -1, p)
        put(Z, i, j, (w+C[t+i][t+j])*pow(D[i]*D[j], -1, p))
    H = [row[:t] for row in inverse(C)[:t]]
    assert Z == H
    ratio = 1
    for (i,j), x in z.items():
        h = H[i][j] if colors[i] < colors[j] else H[j][i]
        ratio = ratio*pow(h, x, p) % p
    assert ratio == 1
    return C, H


def shield(C, b, rng):
    n = len(C)
    A = zero(n+4*b)
    for i in range(n):
        A[i][:n] = C[i]
    m = {}
    for i in range(b):
        x, y = n+i, n+b+3*i
        m[x], m[y], m[y+1], m[y+2] = y, x, y+2, y+1
        for j in range(len(A)):
            if j != x:
                put(A, x, j, rng.randrange(1, p))
        for a, c in combinations(range(y, y+3), 2):
            put(A, a, c, rng.randrange(1, p))
    # Old matching: strip forced leaf pairs.
    left = set(range(n))
    while left:
        v = next(i for i in left if sum(bool(A[i][j]) for j in left) == 1)
        w = next(j for j in left if A[v][j])
        m[v], m[w] = w, v
        left -= {v,w}
    arcs = [{m[j] for j, x in enumerate(row) if x} for row in A]
    for k in range(len(A)):
        for row in arcs:
            if k in row:
                row.update(arcs[k])
    assert all(len(row) == len(A) for row in arcs)
    assert [row[:n] for row in inverse(A)[:n]] == inverse(C)


def check_minors(H):
    n, count = len(H), 0
    for k in range(1, n+1):
        C = list(combinations(range(n), k))
        for I in C:
            for J in C:
                B = [[H[i][j] for j in J] for i in I]
                assert eliminate(B)[1] == k-int(I == J and k % 2)
                count += 1
    return count


def tests():
    rng = Random(10013)
    total = 0
    for t in range(5, 10):
        colors, z = triangles(t)
        check_kernel(colors, z)
        A, H = sample(colors, z, rng)
        total += check_minors(H)
    print("all square submatrices on one sample per t=5..9", total)
    for n in range(1, 13):
        colors, z = doubling(n)
        check_kernel(colors, z)
        if n <= 4:
            A, H = sample(colors, z, rng)
            if n == 1:
                shield(A, len(colors), rng)
    print("doubling n=1..12, raw inverses n=1..4, shield at 12 pins")


if __name__ == "__main__":
    tests()
