"""Exact rational conflict probes. Python 3. Run beside signhit.py.
Edges are (u,v,red) and labels are distinct integers in edge order.
A hit is unconditional. A miss needs the promise in rolle.md.
"""
from math import lcm
from itertools import combinations
from random import Random
from signhit import pfaffian


def coefficient(n,E,k,W):
    if k<0 or k>n//2 or n%2:
        return 0
    bound = (1<<len(E))*max([1]+list(map(abs,W)))**(n//2)
    base = 2*bound+1
    A = [[0]*n for _ in range(n)]
    for (u,v,z),w in zip(E,W):
        a,b = sorted((u,v))
        A[a][b] += w*base**z
    value = pfaffian(A)
    for _ in range(k+1):
        digit = (value+bound)%base-bound
        value = (value-digit)//base
    return digit


def force(E,W,i):
    u,v,_ = E[i]
    return [w if j==i or (u not in e[:2] and v not in e[:2]) else 0
            for j,(w,e) in enumerate(zip(W,E))]


def probe(n,E,k,labels,scalars,i,j):
    assert set(E[i][:2]) & set(E[j][:2])
    den = [(a-labels[i])*(a-labels[j]) if r not in (i,j) else 1
           for r,a in enumerate(labels)]
    scale = lcm(*den)
    W = [s*(scale//d) for s,d in zip(scalars,den)]
    for r in (i,j):
        Q = force(E,W,r)
        if coefficient(n,E,k,Q):
            return Q
    return None


def recover(n,E,k,W):
    unused = set(range(n))
    chosen = []
    while unused:
        v = min(unused)
        for i,(a,b,z) in enumerate(E):
            if W[i] and v in (a,b):
                Q = force(E,W,i)
                if coefficient(n,E,k,Q):
                    W = Q
                    chosen.append(i)
                    unused -= {a,b}
                    break
        else:
            raise AssertionError("lost nonzero coefficient")
    return chosen


def solve(n,E,k):
    W = [1]*len(E)
    if coefficient(n,E,k,W):
        return recover(n,E,k,W)
    for i,j in combinations(range(len(E)),2):
        if set(E[i][:2]) & set(E[j][:2]):
            Q = probe(n,E,k,list(range(len(E))),W,i,j)
            if Q is not None:
                return recover(n,E,k,Q)
    return None


def check():
    rng = Random(425)
    cases = 0
    for _ in range(40):
        n,E,pivots = 0,[],[]
        g = rng.randint(1,2)
        for _ in range(rng.randint(2,6)):
            h = rng.randint(2,4)
            pivots.append((len(E),len(E)+1))
            for i in range(2*h):
                E.append((n+i,n+(i+1)%(2*h),int(i%2==1 and i<2*g)))
            n += 2*h
        labels = rng.sample(range(-100,101),len(E))
        C = [rng.choice([-3,-1,1,2]) for _ in E]
        for t in range(len(pivots)+1):
            k = t*g
            i,j = rng.choice(pivots)
            Q = probe(n,E,k,labels,C,i,j)
            assert Q is not None
            S = recover(n,E,k,Q)
            assert sorted(v for e in S for v in E[e][:2])==list(range(n))
            assert sum(E[e][2] for e in S)==k
            cases += 1
        if g==2:
            i,j = pivots[0]
            assert probe(n,E,1,labels,C,i,j) is None
    print(cases,"signed and rescaled cycle targets passed")
    # The first two squares have equal positive and negative contributions.
    E = [(0,1,0),(2,3,0),(0,3,1),(1,2,0),
         (4,5,0),(6,7,0),(4,6,1),(5,7,0)]
    assert coefficient(8,E,1,[1]*8)==0
    assert solve(8,E,1) is not None
    assert solve(8,E,3) is None
    print("unit cancellation recovered, infeasible case passed")


if __name__=="__main__":
    check()
