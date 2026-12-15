"""Finite checks for fibers.md. Python 3.10+, NetworkX.

Explicit full-image slices and a quadratic fiber example. These
small tests do not invoke a width algorithm or a parity oracle.
"""
from itertools import combinations, product
from random import Random

from tokenstar import pm, local
from paritypool import signatures, compatible

P = 1009


def inverse(M):
    n = len(M)
    A = [row[:] + [int(i==j) for j in range(n)] for i,row in enumerate(M)]
    assert all(len(row)==2*n for row in A)
    for j in range(n):
        z = next((k for k in range(j,n) if A[k][j]%P),None)
        if z is None:
            return None
        A[j],A[z] = A[z],A[j]
        v = pow(A[j][j],-1,P)
        A[j] = [a*v%P for a in A[j]]
        for k in range(n):
            if j!=k and A[k][j]:
                b = A[k][j]
                A[k] = [(a-b*c)%P for a,c in zip(A[k],A[j])]
    return [row[n:] for row in A]


def mul(A,B):
    return [[sum(a*b for a,b in zip(row,col))%P for col in zip(*B)] for row in A]


def minor(B,D,X):
    return [[c for i,c in enumerate(row) if i not in X]+d
            for row,d in zip(B,D)]


def sample(t,r,rng):
    n = t+2
    # Dense internal graph with one missing incidence in each row.
    # The hub columns have r shared neighbors and a private choice.
    U = set(range(n+1))
    E = set(range(2*r))
    missing = rng.sample(range(n+1),n)
    adj = {a:set(range(r)) | {a} for a in range(t)}
    edges = [(u,100+i) for i in range(n) for u in U if u!=missing[i]]
    edges += [(200+a,100+i) for a in range(t) for i in adj[a]]
    exits = []
    for X in combinations(sorted(U-E),1+t-2*r):
        delete = E | set(X)
        if pm((U-delete) | set(range(100,100+n)) | set(range(200,200+t)),
              [(u,v) for u,v in edges if u not in delete]) is not None:
            exits.append(set(X))
    assert len(exits)>=2
    # Find a good frozen point for these tiny tests by seeded sampling.
    for _ in range(100):
        B = [[rng.randrange(1,P) if u!=missing[i] else 0 for u in U]
             for i in range(n)]
        for i,row in enumerate(B):
            j = (missing[i]+1)%(n+1)
            row[j] = (row[j]-sum(row))%P
        inv = inverse([row[:-1] for row in B])
        if inv is None:
            continue
        L = [[(a-b)%P for a,b in zip(inv[2*j],inv[2*j+1])] for j in range(r)]
        Z = inverse([row[:r] for row in L])
        if Z is None:
            continue
        D = [[rng.randrange(1,P) if i in adj[a] else 0 for a in range(t)]
             for i in range(n)]
        if all(inverse(minor(B,D,E | X)) is not None for X in exits):
            break
    else:
        raise AssertionError("no sample")
    assert mul(L,B)==[[(int(u==2*j)-int(u==2*j+1))%P
                       for u in range(n+1)] for j in range(r)]
    assert all(inverse(minor(B,[[] for _ in B],{u})) is not None for u in U)
    return B,D,L,Z,exits,edges


def specialize(site,G):
    B,D,L,Z,exits,edges = site
    r = len(G)
    delta = [[(y-x)%P for x,y in zip(a,b)] for a,b in zip(mul(L,D),G)]
    change = mul(Z,delta)
    new = [[(x+y)%P for x,y in zip(a,b)] for a,b in zip(D,change)]+D[r:]
    assert mul(L,new)==G
    if all(inverse(minor(B,new,set(range(2*r)) | X)) is not None for X in exits):
        return new


def synchronize(sites):
    G = mul(sites[0][2],sites[0][1])
    for k,site in enumerate(sites[1:],1):
        H = mul(site[2],site[1])
        for c in range(P):
            trial = [[(x+c*(y-x))%P for x,y in zip(a,b)] for a,b in zip(G,H)]
            if all(specialize(s,trial) is not None for s in sites[:k+1]):
                G = trial
                break
        else:
            raise AssertionError("synchronization failed")
    return G,[specialize(s,G) for s in sites]


def test_pool(t,r):
    rng = Random(600+t)
    sites = [sample(t,r,rng) for _ in range(2)]
    G,Ds = synchronize(sites)
    n = t+2
    U = range(n+1)
    # Enumerate the parity bases remaining after fixing exterior leaves
    # and duty slots. Only the square test on internal rows remains.
    counts = [0,0,0]
    for pay in product(range(2),repeat=r):
        p = [{2*j for j,i in enumerate(pay) if i==k} for k in range(2)]
        q = [{u+1 for u in row} for row in p]
        names = [(k,u) for k in range(2) for u in U if u not in p[k]]
        for X in combinations(names,2+t-2*r):
            Xs = [{u for k,u in X if k==j} for j in range(2)]
            rem = [item for item in names if item not in X]
            A = []
            for k,(B,_,L,_,exits,edges) in enumerate(sites):
                A.extend([[row[u] if k==j else 0 for j,u in rem]+d
                          for row,d in zip(B,Ds[k])])
            A.extend([[0]*len(rem)+row for row in G])
            ok = inverse(A) is not None
            if len(set(pay))==1:
                k = pay[0]
                if Xs[k] in sites[k][4] and len(Xs[1-k])==1:
                    assert ok
                    counts[0] += 1
            if not ok:
                continue
            counts[1+(len(set(pay))>1)] += 1
            # Verify by independent matching in the original support.
            verts = set(range(200,200+t))
            graph = []
            for k,site in enumerate(sites):
                assert Xs[k].isdisjoint(q[k])
                pos = set(U)-Xs[k]-p[k]-q[k]
                offset = 1000*k
                verts.update(u+offset for u in pos | set(range(100,100+n)))
                graph.extend((a if a>=200 else a+offset,b+offset)
                             for a,b in site[-1] if a>=200 or a in pos)
            assert pm(verts,graph) is not None
    assert all(counts)
    print(t,r,"required diagonals, one payer, split",counts)


def test_fiber():
    # The common image is (y,y^2). Site i uses y=x^2+i and must avoid
    # x=b_i. For w=1/(x-b_i) the relation is
    # (y-i-b_i^2) w^2 - 2 b_i w - 1 = 0.
    nonsq = next(a for a in range(2,P) if pow(a,(P-1)//2,P)==P-1)
    tests = [(i,i+1) for i in range(10)]
    y = next(a for a in range(1,P) if all((a-i-b*b)%P for i,b in tests)
             and any(pow(a-i,(P-1)//2,P)==P-1 for i,_ in tests))
    outside = 0
    for i,b in tests:
        # In Fp[s]/(s^2-nonsq), these pure real/imaginary trials suffice.
        u,v = next((u,v) for j in range(P) for u,v in [(j,0),(0,j)]
                   if (u*u+nonsq*v*v+i-y)%P==0)
        assert (u,v)!=(b,0) and (2*u*v)%P==0
        outside += int(v!=0)
    assert outside
    print("quadratic fibers outside base field",outside)


def test_pruning(n):
    # Core vertices are numbered from 1. Extra positives are the leaves.
    U = set(range(1,n+5))
    H = 100
    T = set(range(200,205))
    V = set(range(H,H+n+3))
    A = [(H,1),(H,2)]
    A += [(H+j,u) for j in range(1,n-1) for u in range(j,j+3)]
    for j,anchor in enumerate((1,n-1,1,n)):
        A.extend([(H+n-1+j,anchor),(H+n-1+j,n+1+j)])
    B = {(u,v) for v,u in A} | {(204,H)} | {(200+j,H+n-1+j) for j in range(4)}
    R = {(n+1,n+2),(n+3,n+4)}
    for prune in [False,True]:
        if prune:
            B.remove((n-2,H+n-2))
        s = (U,V,B,R)
        assert compatible(signatures(s),*R)==prune
        assert all(local(s,set(),{u}) is not None for u in U)
        for i in range(1,n-1):
            mate = local(s,T,{i,i+2},set())
            assert mate is not None
            for j in range(1,n-1):
                u = j if j<i else j+1 if j==i else j+2
                assert mate[H+j]==u
                assert local((U,V,B-{(u,H+j)},R),T,{i,i+2},set()) is None


def test_apices():
    # On row indices 1,2,3,5 this 8-cycle cancels with fixed j=column.
    support = [{0,2},{2,1},{4,0},{1,4}]
    def cycle(js):
        return [[pow(2,(i+1)*j,P) if i in I else 0
                 for I,j in zip(support,js)] for i in (0,1,2,4)]
    assert inverse(cycle(range(1,5))) is None
    assert any(inverse(cycle(js)) for js in product(range(1,5),repeat=4))

    # Core is an 8-cycle, a single edge of weight one suffices.
    # Add two exceptional rows and two exceptional columns, without
    # direct exceptional pairs. Test EVERY support-feasible minor.
    edges = {(i,j) for i in range(4) for j in (i,(i+1)%4)}
    edges.update((i,j) for i in [4,5] for j in range(4) if j!=i-3)
    edges.update((i,j) for j in [4,5] for i in range(4) if i!=j-4)
    hits = 0
    for k in range(1,7):
        for I,J in product(combinations(range(6),k),repeat=2):
            if pm(set(I) | {10+j for j in J},[(i,10+j) for i,j in edges
                                               if i in I and j in J]) is None:
                continue
            def try_one(js):
                def entry(i,j):
                    if (i,j) not in edges:
                        return 0
                    if j>=4:
                        return pow(3,(i+1)*js[j-4],P)
                    if i>=4:
                        return pow(5,(j+1)*js[i-2],P)
                    return 2 if (i,j)==(0,0) else 1
                return inverse([[entry(i,j) for j in J] for i in I]) is not None
            assert any(try_one(js) for js in product(range(1,5),repeat=4))
            hits += 1
    print("apex minor hits",hits)


if __name__=='__main__':
    test_apices()
    test_fiber()
    test_pool(5,2)
    test_pool(7,3)
    for n in range(5,12):
        test_pruning(n)
    print("pruning obstruction and forced edges OK")

