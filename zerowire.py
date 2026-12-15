"""Finite checks of zerowire.md. Python 3.10+, assertions enabled.
Requires skewsite.py in the same directory.
"""
from itertools import combinations
from random import Random

from skewsite import P, add, inv, join, mul, pf, put, rank, sub, transpose, zeros


def unit(n, j):
    return [int(i == j) for i in range(n)]


def times(A, c):
    return [[c*x % P for x in row] for row in A]


def wedge(A, x, y, c):
    for i, j in combinations(range(len(A)), 2):
        put(A, i, j, A[i][j]+c*(x[i]*y[j]-x[j]*y[i]))


def eliminate(A, indices):
    rem = [i for i in range(len(A)) if i not in indices]
    D = sub(A, indices, rem)
    B = inv(sub(A, indices, indices))
    return add(sub(A, rem, rem), mul(mul(transpose(D), B), D))


def make_wiring(n, rng):
    # Slots 0,1 have named children. Each has two private tails.
    # Three ordinary parent names. Other slots are plain.
    d = n+7
    A = zeros(d, d)

    def port(i):
        v = unit(d, i)
        if i in (0, 1):
            v[n+2*i:n+2*i+2] = [rng.randrange(P) for _ in range(2)]
        return v

    for i in (0, 1):
        for x, y in combinations([i, n+2*i, n+2*i+1], 2):
            put(A, x, y, rng.randrange(P))
    for i in range(n):
        wedge(A, port(i), port((i+1) % n), rng.randrange(1, P))
        for name in range(n+4, d):
            if rng.randrange(3):
                wedge(A, unit(d, name), port(i), rng.randrange(1, P))
    return A


def check_wiring(rng):
    trials = nonsingular = 0
    for n in [5, 7, 9]:
        for _ in range(24):
            A = make_wiring(n, rng)
            I = list(range(1, n))
            J = list(range(3, n))
            C = sub(A, I, I)
            direct = eliminate(A, I)
            stepped = eliminate(eliminate(A, J), [1, 2])
            assert stepped == direct
            # Basis computation using h_0=1, independent of pivot order.
            h = [[1]]+times(mul(inv(C), sub(A, I, [0])), -1)
            assert all(v[0] for v in h)
            assert not any(map(any, mul(sub(A, range(n), range(n)), h)))
            marker = mul(transpose(h), sub(A, range(n), range(n, len(A))))[0]
            assert direct[0][1:] == marker
            scale = rng.randrange(2, P)
            rescaled = eliminate(times(A, scale), I)
            assert rescaled == times(direct, scale)
            assert times([rescaled[0]], pow(scale, -1, P))[0] == direct[0]
            # I crosses the first index evenly, so no permutation sign.
            val = pf(A)
            assert val == pf(C)*pf(direct) % P
            assert bool(val) == (rank(A) == len(A))
            nonsingular += bool(val)
            trials += 1
    assert nonsingular
    print("signed wiring tests / nonsingular", trials, nonsingular)


def check_replacements():
    A = zeros(5, 5)
    for i in range(5):
        put(A, i, (i+1) % 5, 1)

    def exposed(S):
        R = sorted(set(range(5))-S)
        return pf(sub(A, R, R)) != 0

    H = {0, 1, 2}
    assert exposed(H) and all(exposed({v}) for v in range(5))
    options = [{u for u in H if exposed(H-{u} | {v})} for v in [3, 4]]
    assert options == [{0}, {2}] and not exposed({1, 3, 4})
    print("C5 individual replacements exist, simultaneous pair fails")


def check_paths(rng):
    trials = 0
    for k in range(1, 8):
        for _ in range(12):
            # Include isolated matched pairs in the complement.
            sizes = [rng.choice([2, 4, 6, 8]) for _ in range(k)]+[2, 2]
            n = sum(sizes)
            base, T, Q = zeros(n, n), [], []
            first = 0
            for j, size in enumerate(sizes):
                if j < k:
                    T.append(first)
                    Q.append(first+size-1)
                for i in range(first, first+size-1):
                    put(base, i, i+1, rng.choice([1, -1]))
                first += size
            R = inv(base)
            cross = sub(R, T, Q)
            assert rank(cross) == k and sub(R, Q, Q) == zeros(k, k)
            goal = zeros(k, k)
            for i, j in combinations(range(k), 2):
                put(goal, i, j, rng.randrange(P))
            S = inv(cross)
            Z = mul(mul(S, goal), transpose(S))
            changed = [row[:] for row in base]
            for i, j in combinations(range(k), 2):
                put(changed, Q[i], Q[j], Z[i][j])
            assert sub(inv(changed), T, T) == goal
            trials += 1
    print("prescribed inverse blocks realized", trials)


def check_border(rng):
    count = 0
    for _ in range(80):
        A, E = zeros(8, 8), zeros(4, 4)
        for block in (A, E):
            for i, j in combinations(range(len(block)), 2):
                if i//2 == j//2 or rng.randrange(3) == 0:
                    put(block, i, j, rng.randrange(1, P))
        Y = [[rng.randrange(P) for _ in range(4)] for _ in range(8)]
        C = join(A, Y, E)
        if rank(A) < 8 or rank(C) < 12:
            continue
        expected = inv(add(E, mul(mul(transpose(Y), inv(A)), Y)))
        assert sub(inv(C), range(8, 12), range(8, 12)) == expected
        count += 1
    assert count
    print("invertible border tests", count)


if __name__ == '__main__':
    generator = Random(22149)
    check_replacements()
    check_wiring(generator)
    check_paths(generator)
    check_border(generator)
