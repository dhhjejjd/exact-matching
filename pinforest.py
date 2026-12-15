"""Local finite checks for pinforest.md. Python 3.10+ with assertions.
Uses only standard Python and the field helpers in skewsite.py.
"""
from itertools import combinations
from random import Random
from skewsite import P, add, inv, mul, pf, put, rank, sub, transpose, zeros


def nz(r):
    return r.randrange(1, P)


def components(A):
    # Matched indices differ by XOR 1. Compute reachability directly.
    n = len(A)
    reach = [{v ^ 1 for v in range(n) if A[u][v]} for u in range(n)]
    for k in range(n):
        for i in range(n):
            if k in reach[i]:
                reach[i] |= reach[k]
    parts = {frozenset(j for j in reach[i] if i in reach[j]) for i in range(n)}
    left, core = [], []
    while parts:
        S = min((C for C in parts if not any(
            reach[i] & C for D in parts if D != C for i in D)), key=min)
        mate = frozenset(v ^ 1 for v in S)
        parts.remove(S)
        if S == mate:
            core.extend(sorted(S))
        else:
            parts.remove(mate)
            left.extend(sorted(mate))
    return left, [v ^ 1 for v in left], core


def scc_test(r):
    checks = 0
    for _ in range(600):
        n = r.choice([8, 10, 12, 14])
        C = zeros(n, n)
        for i, j in combinations(range(n), 2):
            if (i ^ 1) == j or r.randrange(5) == 0:
                put(C, i, j, nz(r))
        L, R, S = components(C)
        assert len(set(L+R+S)) == len(L+R+S) == n
        assert not any(C[i][j] for i in L for j in L+S)
        if not L or not S or rank(C) < n:
            continue
        B = inv(C)
        D, Y = sub(C, R, R), sub(C, R, S)
        X, J = inv(sub(C, L, R)), inv(sub(C, S, S))
        U = mul(transpose(X), Y)
        assert sub(B, S, S) == J
        assert sub(B, L, S) == mul(U, J)
        assert sub(B, R, L) == X
        assert sub(B, L, L) == add(mul(mul(transpose(X), D), X),
                                  mul(mul(U, J), transpose(U)))
        checks += 1
    assert checks
    print("condensations / mixed inverse checks", 600, checks)


def jacobian(R, T, edges):
    # Row per edge. Columns are upper triangular measured entries.
    return [[(R[i][b]*R[a][j]-R[i][a]*R[b][j]) % P
             for i, j in combinations(T, 2)] for a, b in edges]


def gate_test(r):
    tests = updates = 0
    for _ in range(45):
        # A random rooted tree. Each bag owns a new matched pair.
        # An old occurrence may be copied to any child, at most 3 per cut.
        m = r.randrange(3, 8)
        bags, connectors, occurrences, anchors = [], [], [], []
        gates, raw, q, parts = [], [], [], []
        size = 0
        for i in range(m):
            bag = {}
            local = []
            for v in [2*i, 2*i+1]:
                bag[v] = size
                local.append(size)
                occurrences.append([(size, 1)])
                size += 1
            if i:
                parent = bags[r.randrange(i)]
                for v in r.sample(sorted(parent), r.randint(1, min(3, len(parent)))):
                    prev = parent[v]
                    copy, g = size, size+1
                    size += 2
                    bag[v] = copy
                    local.extend([copy, g])
                    x, y = nz(r), nz(r)
                    gates.extend([(g, prev, x), (g, copy, y)])
                    connectors.append((g, prev, x))
                    a = dict(occurrences[v])[prev]
                    occurrences[v].append((copy, -a*x*pow(y, -1, P) % P))
            for v, w in combinations(sorted(bag), 2):
                if v >= 2*i or (w >= 2*i and r.randrange(4) != 0):
                    raw.append((v, w, bag[v], bag[w], nz(r)))
            parts.append(local)
            bags.append(bag)
        q = [None]*size
        for opts in occurrences:
            v, s = r.choice(opts)
            anchors.append(v)
            for j, a in opts:
                q[j] = a*pow(s, -1, P) % P
        C, A = zeros(size, size), zeros(2*m, 2*m)
        for i, j, x in gates:
            put(C, i, j, x)
        for u, v, i, j, x in raw:
            put(C, i, j, x)
            put(A, u, v, x*q[i]*q[j])
        assert rank(A) == 2*m
        R, H = inv(C), inv(A)
        assert sub(R, anchors, anchors) == H
        T = r.sample(range(2*m), min(6, 2*m))
        edges = [(a, b) for a, b, _ in gates]+[(x, y) for _, _, x, y, _ in raw]
        JS = jacobian(R, [anchors[i] for i in T], edges)
        JA = jacobian(H, T, [(u, v) for u, v, _, _, _ in raw])
        assert rank(JS) == rank(JA)
        for i, (_, _, a, b, _) in enumerate(raw):
            assert JS[len(gates)+i] == [(z*q[a]*q[b]) % P for z in JA[i]]
        tests += 1
        # Independently close all connectors as a low-dimensional update.
        D = [row[:] for row in C]
        pins = sorted({v for i, j, _ in connectors for v in [i, j]} | set(anchors))
        for i, j, _ in connectors:
            put(D, i, j, 0)
        if rank(D) != size:
            continue
        F = sub(inv(D), pins, pins)
        W = sub(add(C, D, -1), pins, pins)
        unit = [[int(i == j) for j in pins] for i in pins]
        assert mul(inv(add(unit, mul(F, W))), F) == sub(R, pins, pins)
        # One whole leaf is eliminated into its parent.
        I = parts[-1]
        O = [v for v in range(size) if v not in I]
        Z = sub(C, O, I)
        V = add(sub(C, O, O), mul(mul(Z, inv(sub(C, I, I))), transpose(Z)))
        assert inv(V) == sub(R, O, O)
        updates += 1
    print("gate normalizations and Jacobians / connector updates", tests, updates)


def pin_test(r):
    pairs = list(combinations(range(3), 2))
    for mask in range(8):
        weights = [nz(r) for _ in range(3)]
        derivative = []
        for pos, (i, j) in enumerate(pairs):
            if (mask >> pos) & 1:
                row = [0]*3
                h = nz(r)
                row[i], row[j] = h*weights[j] % P, h*weights[i] % P
                derivative.append(row)
        assert rank(derivative) == len(derivative)
    # Four pins, each a pendant gate incident to one copy.
    C = zeros(10, 10)
    for i in range(4):
        put(C, i, 4+i, 1)
        put(C, 4+i, 8, 1)
        put(C, 4+i, 9, i+1)
    put(C, 8, 9, 1)
    H = sub(inv(C), range(4), range(4))
    assert all(H[i][j] for i, j in combinations(range(4), 2))
    assert pf(H) == 0 and rank(H) == 2
    formal = zeros(4, 4)
    for i, j in combinations(range(4), 2):
        put(formal, i, j, 1)
    assert pf(formal) == 1
    print("three-pin patterns", 8, "four-pin rank / independent rank", rank(H), rank(formal))


if __name__ == '__main__':
    rng = Random(678942)
    pin_test(rng)
    scc_test(rng)
    gate_test(rng)
