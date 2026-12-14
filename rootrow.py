"""Finite checks for rootrow.md. Python 3.10+, SymPy, beside faces.py.
Exact enumeration stands in for the optimization and circuit oracles.
"""
from itertools import combinations,product
from math import lcm
from random import Random
from faces import match,parts


def blocks(E,A,B,z):
    todo = [p|q for p,q in parts(A,B,E)]
    while todo:
        for length in range(1,len(todo)+1):
            S = next((S for S in combinations(todo,length) if z[A^sum(S)]==z[A]),None)
            if S:
                break
        assert S
        yield sum(S)
        for C in S:
            todo.remove(C)


def solve(E,F,z,w,k,D):
    # F is the list of all matching masks at the prescribed transfer totals.
    if not F:
        return None
    A,B = min(F,key=w.get),max(F,key=w.get)
    if not w[A]<=k<=w[B]:
        return None
    L = lcm(*range(1,D+1))
    H = sum(L-i for i in range(1,D+1))
    near = k-w[A]+L<=H
    bound = 2*(k-w[A] if near else (L-1)*D)
    for t in range(min(bound,len(E))+1):
        for P in combinations(range(len(E)),t):
            mask = sum(1<<i for i in P)
            M = (min if near else max)((N for N in F if N&mask==mask),key=w.get,default=None)
            if M is None or w[M]<k or (w[M]-k)%L:
                continue
            if w[M]==k:
                return M
            if near:
                continue
            rem = list(blocks(E,A,M,z))
            while w[M]>k:
                for i in range(1,D+1):
                    same = [C for C in rem if w[M]-w[M^C]==i]
                    if len(same)>=L//i:
                        for C in same[:L//i]:
                            M ^= C
                            rem.remove(C)
                        break
                else:
                    raise AssertionError('descent')
            assert w[M]==k
            return M
    return None


def check(E,z,w,target):
    allM = list(z)
    F = [M for M in allM if z[M]==target]
    for M,N in combinations(F,2):
        for C in blocks(E,M,N,z):
            assert abs(w[M^C]-w[M])<=2
    S = {w[M] for M in F}
    for k in range(min(S)-1,max(S)+2):
        M = solve(E,F,z,w,k,2)
        assert (M is not None)==(k in S)
        if M is not None:
            assert M in F and w[M]==k
    # This test family is centrally symmetric about the prescribed z.
    assert all(tuple(2*t-a for t,a in zip(target,z[M])) in set(z.values()) for M in allM)
    law = any(len({(w[M]+sum(a*b for a,b in zip(z[M],bvec)))%2 for M in allM})==1
              for bvec in product(range(2),repeat=len(target)))
    assert S==set(range(min(S),max(S)+1,2 if law else 1))
    return len(S),law


if __name__=='__main__':
    rng = Random(63)
    rows = []
    for h in (3,4,5):
        E = tuple((a+4*i,b+4*i) for i in range(h+2)
                  for a,b in [(0,1),(2,3),(0,2),(1,3)])
        F = list(match(list(range(4*(h+2))),E))
        for _ in range(12):
            # h switches around a transfer ring, plus two zero-transfer switches.
            # Shifting the last weight by a linear form of z keeps all block costs.
            potential = [rng.randrange(-1000,1000) for i in range(h)]
            fees = [rng.choice([0,1,2]) for i in range(3)]
            z,w = {},{}
            for M in F:
                bit = [(M>>(4*i))&1 for i in range(h+2)]
                z[M] = tuple(bit[i]-bit[(i+1)%h] for i in range(h))
                w[M] = sum(a*b for a,b in zip(z[M],potential))+sum(a*b for a,b in zip(fees,[bit[0],*bit[h:]]))
            rows.append(check(E,z,w,(0,)*h))
    print('instances, one parity, peak support',len(rows),sum(b for n,b in rows),max(n for n,b in rows))
    # Nine independent squares. Transfer constraints are the four
    # fundamental rectangle sums on a 3 by 3 array (cographic K3,3).
    from sympy import Matrix
    from sympy.matrices.normalforms import hermite_normal_form
    rect = Matrix([[(int(u==i)-int(u==2))*(int(v==j)-int(v==2))
                    for u,v in product(range(3),repeat=2)]
                   for i,j in product(range(2),repeat=2)])
    assert rect.rank()==4
    for k in range(1,5):
        for I in combinations(range(4),k):
            for J in combinations(range(9),k):
                assert abs(rect.extract(I,J).det())<=1
    E = tuple((a+4*i,b+4*i) for i in range(9)
              for a,b in [(0,1),(2,3),(0,2),(1,3)])
    V = [Matrix([(M>>(4*i))&1 for i in range(9)])
         for M in match(list(range(36)),E)]
    assert len(V)==512
    # The first four pivot columns form the identity, so the free
    # coordinates on 2,5,6,7,8 give an integral kernel basis.
    assert rect.extract(range(4),[0,1,3,4])==Matrix.eye(4)
    basis = Matrix.hstack(*rect.nullspace())
    assert all(t.is_Integer for t in basis)
    W = [x for x in V if (rect*x).is_zero_matrix]
    assert hermite_normal_form(Matrix.hstack(*W))==hermite_normal_form(basis)
    print('K3,3 cographic kernel lattice passed')

