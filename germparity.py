"""Reproducible finite checks for germparity.md, Python 3.10+ and NetworkX.

Run from the repository with assertions on. These are local comparisons,
not an implementation of Hamada-Iwata or of the full FPT algorithm.
"""
from itertools import combinations, product
from random import Random

from fibers import P, inverse, mul, sample, synchronize, test_pool


def quotient_test(t, r):
    rng = Random(101*t+r)
    sites = [sample(t, r, rng) for _ in range(2)]
    G, Ds = synchronize(sites)
    n = t+2
    # fibers.sample uses B with B*1=0. Hence y=-1, and our G
    # has the opposite sign to fibers.G but the same row space.
    R = [mul(inverse([row[:-1] for row in site[0]]), D)
         for site, D in zip(sites, Ds)]
    for rows in R:
        rows.append([0]*t)
        assert [[(a-b) % P for a, b in zip(rows[2*j], rows[2*j+1])]
                for j in range(r)] == G
    piv = next(J for J in combinations(range(t), r)
               if inverse([[row[j] for j in J] for row in G]) is not None)
    inv = inverse([[row[j] for j in piv] for row in G])

    def vector(i, u):
        z = [-x % P for x in R[i][u]]
        killed = mul(mul([[z[j] for j in piv]], inv), G)[0]
        return [1-i, i]+[(z[j]-killed[j]) % P for j in range(t) if j not in piv]

    names = list(product(range(2), range(n+1)))
    vec = {a: vector(*a) for a in names}
    hits = [0, 0]
    for chosen in combinations(names, 2+t-r):
        small = inverse([vec[a] for a in chosen]) is not None
        rem = [a for a in names if a not in chosen]
        A = []
        for i, (site, D) in enumerate(zip(sites, Ds)):
            A.extend([[row[u] if i == j else 0 for j, u in rem]+d
                      for row, d in zip(site[0], D)])
        A.extend([[0]*len(rem)+row for row in G])
        assert small == (inverse(A) is not None)
        hits[small] += 1
    assert all(hits)
    print("quotient", t, r, "singular/nonsingular", hits)


def transpose(A):
    return list(map(list, zip(*A)))


def pivot_test(seed, steps):
    # A synthetic chain of masked pivots. The inside set at each step
    # is two fresh columns, viewed after transposing on alternate steps.
    # Explicitly keep all dummy rows/columns in the numerical calculation.
    rng = Random(seed)
    n = steps+3
    C = [[rng.randrange(P) for _ in range(n)] for _ in range(n)]
    D = [row[:] for row in C]
    rows = [{i: 1} for i in range(n)]
    cols = [{i: 1} for i in range(n)]
    free_rows, free_cols = list(range(1, n)), list(range(n))
    c = 0

    def entry(x, y):
        return sum(a*b*C[i][j] for i, a in rows[x].items()
                   for j, b in cols[y].items()) % P

    checks = 0
    for _ in range(steps):
        g, w = free_cols.pop(), free_cols.pop()
        pivot = D[c][g]
        assert pivot == entry(c, g) != 0 and D[c][w] == entry(c, w) != 0
        inv = pow(pivot, -1, P)
        # Add the new restricted row and copied column, then pivot.
        last = [a if j in (g, w) else 0 for j, a in enumerate(D[c])]
        new = []
        for row in D:
            a = row[g]*inv % P
            new.append([(x-a*y) % P for x, y in zip(row, last)]+[a])
        new.append([(-v*inv) % P for v in last]+[inv])
        # Update using only original C entries.
        alpha = entry(c, w)*pow(entry(c, g), -1, P) % P
        cols.append({j: a*inv % P for j, a in cols[g].items()})
        cols[w] = {**cols[w], **{j: -alpha*a % P for j, a in cols[g].items()}}
        cols[g] = {}
        rows.append({})
        D = new
        # Ignore internal entries. A tip has no exterior neighbors.
        for i, rdir in enumerate(rows):
            for j, cdir in enumerate(cols):
                if rdir and cdir:
                    assert D[i][j] == entry(i, j)
                    checks += 1
        C, D = transpose(C), transpose(D)
        rows, cols = cols, rows
        free_rows, free_cols = free_cols, free_rows
        c = w
    return checks


def convolution(x, y):
    return [sum(x[j]*y[i-j] for j in range(i+1)) % P for i in range(len(x))]


def add(x, y, sign=1):
    return [(a+sign*b) % P for a, b in zip(x, y)]


def germ(b, a, w, n, length):
    # Y=(u^2+z)^2, z is a product of n frozen inputs. Interpolate
    # (X,0,...,0) and (a,w,1,...,1). Thus u=(1-s)X+s*a, z=w*s^n.
    z = [0]*length
    z[n] = w
    X = [b]+[0]*(length-1)
    jac = 4*pow(b, 3, P) % P
    assert jac

    def evaluate():
        u = add(X, [0]+X[:-1], -1)
        u[1] = (u[1]+a) % P
        q = add(convolution(u, u), z)
        return u, q, convolution(q, q)

    for j in range(1, length):
        X[j] = -evaluate()[2][j]*pow(jac, -1, P) % P
    u, q, y = evaluate()
    assert y == [pow(b, 4, P)]+[0]*(length-1)
    return u, q


def branch_test():
    count = 0
    for n, b in product((1, 5, 17, 33), (1, 7, 113)):
        length = 2*n+3
        u, q = germ(b, 31, 2, n, length)
        v, r = germ(b, 41, 5, n, length)
        assert q == r and q[0] == b*b % P  # same square-root branch
        diff = add(u, v, -1)
        assert not any(diff[:n]) and diff[n] == 3*pow(2*b, -1, P) % P
        # A different free-coordinate choice with the same z gives identity.
        assert germ(b, 43, 2, n, length)[0] == u
        count += 1
    print("nonlinear branch checks", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    quotient_test(3, 1)
    quotient_test(5, 2)
    test_pool(5, 2)
    print("pivot comparisons", sum(pivot_test(i, 12) for i in range(10)))
    branch_test()
