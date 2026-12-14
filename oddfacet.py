"""Tiny exact oracle comparisons for oddfacet.md. Python 3.10+.
Enumerate products of K4 matchings. Use planar convex hulls in place of IP.
"""
from itertools import product, combinations
from fractions import Fraction as F
from random import Random


def sub(x,y):
    return x[0]-y[0],x[1]-y[1]


def det(x,y):
    return x[0]*y[1]-x[1]*y[0]


def dot(a,x):
    return a[0]*x[0]+a[1]*x[1]


def side(a,b,x):
    return det(sub(b,a),sub(x,a))


def hull(P):
    def chain(L):
        H = []
        for v in L:
            while len(H)>1 and side(H[-2],H[-1],v)<=0:
                H.pop()
            H.append(v)
        return H
    P = sorted(set(P))
    if len(P)<3:
        return P
    return chain(P)[:-1]+chain(reversed(P))[:-1]


def inside(H,t):
    if len(H)<2:
        return t in H
    if len(H)==2:
        return side(*H,t)==0 and dot(sub(t,H[0]),sub(t,H[1]))<=0
    return all(side(a,b,t)>=0 for a,b in zip(H,H[1:]+H[:1]))


def parity_max(P,ok,u):
    # P maps assignments to z; ok is the set of desired parity.
    A = max(P,key=lambda m:(dot(u,P[m]),P[m]))
    if A in ok:
        return dot(u,P[A])
    v = P[A]
    normals = [c for c in product((-1,0,1),repeat=2)
               if c!=(0,0) and all(dot(c,sub(v,y))>=0 for y in P.values())
               and any(y!=v and dot(c,sub(v,y))==0 for y in P.values())]
    a,b = normals
    p,q = F(det(u,b),det(a,b)),F(det(a,u),det(a,b))
    assert min(p,q)>=0
    predicted = []
    found = []
    for i,j in product((0,1),repeat=2):
        N = next((m for m in ok if (i or dot(a,sub(v,P[m]))==0)
                  and (j or dot(b,sub(v,P[m]))==0)),None)
        if N is None:
            continue
        predicted.append(dot(u,v)-i*p-j*q)
        for r in range(len(A)):
            B = A[:r]+(N[r],)+A[r+1:]
            if B in ok:
                found.append(dot(u,P[B]))
    assert max(predicted,default=None)==max(found,default=None)
    return max(found,default=None)


def test(costs,noise):
    # Each K4 has three matching choices projecting to 0,e1,e2.
    # Noise on only one block bounds the residual even on long groups.
    P = {m:(m.count(1),m.count(2)) for m in product(range(3),repeat=len(costs))}
    w = {m:sum(costs[i][j] for i,j in enumerate(m))+noise[m[0]] for m in P}
    H = hull(P.values())
    B = 1+2*len(costs)
    E = {}
    calls = 0
    for b in product((0,1),repeat=2):
        for c in range(2):
            ok = {m for m in P if (w[m]-dot(b,P[m]))%2==c}
            for u in product(range(-2,3),repeat=2):
                assert parity_max(P,ok,u)==max((dot(u,P[m]) for m in ok),default=None)
                calls += 1
            E[b,c] = hull([tuple((B-1)*x[j]+P[m][j] for j in range(2))
                           for x in H for m in ok])
    blocked = 0
    for t in product(range(len(costs)+1),repeat=2):
        if not inside(H,t):
            continue
        vals = {w[m] for m in P if P[m]==t}
        # In this simplex product the integer fiber hull gives the LP interval.
        for k in range(min(vals),max(vals)+1):
            yes = all(inside(E[b,(k-dot(b,t))%2],tuple(B*x for x in t))
                      for b in product((0,1),repeat=2))
            assert yes==(k in vals)
            blocked += not yes
    return calls,blocked


if __name__=='__main__':
    rng = Random(72)
    rows = []
    for h in (2,3,4):
        for _ in range(8):
            a,b = rng.randrange(20),rng.randrange(20)
            costs = [(0,a,b)]*h
            for noise in [(0,1,2),(2,0,0),(1,1,1)]:
                rows.append(test(costs,noise))
    print('cases, parity objectives, rejected gaps',len(rows),*map(sum,zip(*rows)))
    assert sum(z for n,z in rows)>0

