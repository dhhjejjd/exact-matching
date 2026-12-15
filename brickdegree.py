"""Finite checks of brickdegree.md. Python >=3.10, assertions and NetworkX."""
from itertools import combinations
from random import Random

import networkx as nx

from longrelation import p, triangles, doubling, sample, inverse, zero, put
from slotpivot import pm


def pf(A, labels):
    """Recursive Laplace expansion for small chosen submatrices."""
    if not labels:
        return 1
    i = labels[0]
    return sum((-1)**(j+1)*A[i][labels[j]]*pf(A,labels[1:j]+labels[j+1:])
               for j in range(1,len(labels)) if A[i][labels[j]]) % p


def relation(Y, colors, z):
    left, right = 1, 1
    for (a,b), e in z.items():
        h = Y[a][b] if colors[a] < colors[b] else Y[b][a]
        if e > 0:
            left = left*pow(h,e,p) % p
        else:
            right = right*pow(h,-e,p) % p
    return (left-right) % p


def check(family, u, rng, graph_test=False):
    colors, z = family
    C, H = sample(colors,z,rng)
    n, t = len(C),len(colors)
    A = zero(n+u)
    for i in range(n):
        A[i][:n] = C[i]
    for j in range(n,n+u):
        for i in range(j):
            put(A,i,j,rng.randrange(1,p))
    full = inverse(A)
    U = list(range(n,n+u))
    K1 = inverse([row[n:] for row in full[n:]])
    N = zero(t)
    pivot = pf(full,U)
    assert pivot
    for i,j in combinations(range(t),2):
        v = sum(full[i][n+a]*K1[a][b]*full[j][n+b]
                for a in range(u) for b in range(u))
        assert (full[i][j]+v) % p == H[i][j]
        if (i,j) in z:
            val = pf(full,[i,j]+U)
            assert val == H[i][j]*pivot % p
            put(N,i,j,val)
    assert relation(N,colors,z) == 0

    # Alternate specialization: K singular of corank two.
    Z = zero(t+u)
    J = list(range(t,t+u))
    for j in J[:-2:2]:
        put(Z,j,j+1,1)
    for i in range(t):
        for j in J[-2:]:
            put(Z,i,j,rng.randrange(1,p))
    assert pf(Z,J) == 0
    for i,j in z:
        a,b = J[-2:]
        val = pf(Z,[i,j]+J)
        assert val == (Z[i][b]*Z[j][a]-Z[i][a]*Z[j][b]) % p
        put(N,i,j,val)
    assert relation(N,colors,z) != 0
    d = sum(max(0,e) for e in z.values())
    assert d*(1+u//2) > t+u
    print('pins, helpers, degree', t+u,u,d*(1+u//2))

    if graph_test:
        G = nx.Graph()
        G.add_nodes_from(range(len(A)))
        G.add_edges_from((i,j) for i,j in combinations(G,2) if A[i][j])
        assert nx.node_connectivity(G) >= u
        tested = 0
        # For given deleted old vertices and fixed total, helpers are symmetric.
        for k in range(2,u+1,2):
            for r in range(k+1):
                for S in combinations(range(n),r):
                    assert pm(G.subgraph(set(G)-set(S)-set(U[:k-r])))
                    tested += 1
        print('deletions modulo helper permutations',tested)


if __name__ == '__main__':
    rng = Random(84385)
    check(triangles(5),6,rng)
    check(triangles(7),4,rng,True)
    for i in range(1,5):
        check(doubling(i),2*i+2,rng)
