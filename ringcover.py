"""Finite checks for ringcover.md. Python 3.10+, standard library only.
All polynomial tests compare dictionaries of monomials exactly.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb
from random import Random


def edge(i,q):
    return frozenset([i%q,(i+1)%q])


def statuses(q):
    """All matchings on the cycle keyed by the exposed terminal set."""
    V = frozenset(range(q))
    result = {}
    for mask in range(1<<q):
        M = frozenset(i for i in V if mask>>i&1)
        W = frozenset().union(*(edge(i,q) for i in M))
        if len(W)!=2*len(M):
            continue
        assert V-W not in result
        result[V-W] = M
    return result


def switch_checks(q,D,stats):
    def switches(X,Y,x):
        return {y for y in X^Y if y!=x and X^{x,y} in D and Y^{x,y} in D}

    for t in range(3,q,2):
        A = frozenset(range(t))
        assert switches(A,frozenset([t]),t)=={0}
        assert switches(A,frozenset(range(2,t+2)),0)=={1}
        stats['promotions'] += 1
    V = frozenset(range(q))
    for X,M in D.items():
        for i in M:
            e = edge(i,q)
            x,y = sorted(e)
            assert switches(X,V,x)=={y}
            assert switches(X|e,V-e,x)=={y}
            stats['forced paths'] += 1


def gadget(q,stretched,parallel):
    """External names 0..q-1. Every second edge may become a three-edge path."""
    E = []
    n = q
    for i in range(q):
        j = (i+1)%q
        if stretched and i%2==0:
            E.extend([(i,n),(n,n+1),(n+1,j)])
            n += 2
        else:
            E.append((i,j))
        if parallel and i in (0,1):
            E.append(E[-1])
    return n,E


def configurations(n,E,terminals):
    """Match every private vertex and any subset of the terminals."""
    adj = defaultdict(list)
    for j,(x,y) in enumerate(E):
        adj[x].append((y,j))
        adj[y].append((x,j))

    def visit(U,exposed,M):
        if not U:
            yield frozenset(exposed),tuple(sorted(M))
            return
        v = min(U,key=lambda x:(x in terminals,len(adj[x]),x))
        if v in terminals:
            yield from visit(U-{v},exposed|{v},M)
        for w,j in adj[v]:
            if w in U:
                yield from visit(U-{v,w},exposed,M+[j])
    yield from visit(set(range(n)),set(),[])


def multiply(L,R):
    # Independent commuting variables on edge copies, including parallel ones.
    return Counter(tuple(sorted(A+B)) for A in L for B in R)


def odd_check(n,E,Y,q):
    """Check a doubled closed vector by degrees and component lengths."""
    adj = defaultdict(list)
    for i,num in enumerate(Y):
        assert num in (0,1,2)
        a,b = E[i]
        adj[a].extend([b]*num)
        adj[b].extend([a]*num)
    assert all(len(adj[x])==2 for x in range(n))
    left = set(range(n))
    while left:
        start = left.pop()
        seen = [start]
        for x in seen:
            for y in adj[x]:
                if y in left:
                    left.remove(y)
                    seen.append(y)
        assert len(seen)%2==0 or len(seen)>=q


def single(q,D,stretch,parallel,stats):
    n,E = gadget(q,stretch,parallel)
    V = frozenset(range(q))
    F = defaultdict(list)
    for X,M in configurations(n,E,V):
        F[X].append(M)
    assert set(F)==set(D)
    for X,H in D.items():
        for i in H:
            e = edge(i,q)
            assert multiply(F[X],F[V])==multiply(F[X|e],F[V-e])
            stats['polynomial identities'] += 1
    # A common leading-term order, including nontrivial parallel choices.
    for seed in (1,72,134):
        indices = list(range(len(E)))
        Random(seed).shuffle(indices)
        def lead(X):
            M = max(F[X],key=lambda L:sum(1<<indices[i] for i in L))
            return [int(i in M) for i in range(len(E))]
        z = lead(V)
        singles = [lead(frozenset([i])) for i in V]
        one = [lead(V-edge(i,q)) for i in V]
        Y = [2*z[j]+sum(B[j]-z[j] for B in one) for j in range(len(E))]
        assert all((q-1)*u==2*(sum(B[j] for B in singles)-z[j]) for j,u in enumerate(Y))
        odd_check(n,E,Y,q)
        # Integer costs with the same value at every singleton.
        w = [3+(0 if x<q else x)+(0 if y<q else y) for x,y in E]
        c, = {sum(w[j] for j in M) for X,L in F.items() if len(X)==1 for M in L}
        assert sum(a*b for a,b in zip(Y,w))==2*c+3
        stats['closed witnesses'] += 1


def coupled(stats):
    """Two rings, an independent alternating square, and dead links."""
    n,E = gadget(5,True,False)
    m,F = gadget(5,False,True)
    E.extend((x+n,y+n) for x,y in F)
    t = n+m
    E.extend([(t,t+1),(t+1,t+2),(t+2,t+3),(t+3,t),(t+4,t+5)])
    dead = len(E)
    E.extend([(0,t+4),(n,t+4),(t,t+4)])
    A,B = frozenset(range(5)),frozenset(range(n,n+5))
    rows = defaultdict(list)
    for X,M in configurations(t+6,E,A|B):
        assert max(M)<dead
        rows[X&A,X&B].append(M)
    for (a,b),(c,d) in combinations(rows,2):
        assert multiply(rows[a,b],rows[c,d])==multiply(rows[c,b],rows[a,d])
        stats['rectangles'] += 1


def host(m,k,q):
    """Original graph. Return order, edges, red indices and path records."""
    n = m*q
    L = m+2*k+2
    E = [(j*q+i,j*q+(i+1)%q) for j in range(m) for i in range(q)]
    red = list(range(len(E)))
    paths = {}
    order = n+L
    def path(x,y):
        nonlocal order
        chain = [x]+list(range(order,order+q-1))+[y]
        order += q-1
        paths[x,y] = list(range(len(E),len(E)+q))
        E.extend(zip(chain,chain[1:]))
    for x in range(n):
        for y in range(n,n+L):
            path(x,y)
    for x,y in combinations(range(n,n+L),2):
        path(x,y)
    return order,E,red,paths


def test_host(m,k,q,stats):
    n,E,red,paths = host(m,k,q)
    offset = m*q
    L = m+2*k+2
    for r in range(k+2):
        # r consecutive triples, all remaining sites choose a singleton.
        # Also close a few singleton rings by half cycles.
        for closed in range(m-r+1):
            Y = [0]*len(E)
            out = []
            for j in range(m):
                if j>=m-closed:
                    Y[j*q:(j+1)*q] = [1]*q
                    continue
                t = 3 if j<r else 1
                out.extend(range(j*q,j*q+t))
                for i in range(t,q,2):
                    Y[j*q+i] = 2
            active = {(x,offset+i):2 for i,x in enumerate(out)}
            rest = list(range(offset+len(out),offset+L))
            if len(rest)==1:
                continue
            if len(rest)%2:
                active.update({e:1 for e in combinations(rest[:3],2)})
                rest = rest[3:]
            active.update({(x,y):2 for x,y in zip(rest[::2],rest[1::2])})
            for e,P in paths.items():
                a = active.get(e,0)
                for i,j in enumerate(P):
                    Y[j] = a if i%2==0 else 2-a
            odd_check(n,E,Y,q)
            assert sum(Y[i] for i in red)==m*(q-1)-2*r+closed
            stats['host completions'] += 1


def test():
    stats = Counter()
    for q in (5,7,9,11):
        D = statuses(q)
        switch_checks(q,D,stats)
        for stretch,parallel in product((False,True),repeat=2):
            single(q,D,stretch,parallel,stats)
        for d in range(10):
            for t in range(d+1):
                assert comb(d,t)*(q-1)**(d-t)<=q**d
        test_host(4,2,q,stats)
    coupled(stats)
    print(dict(stats))


if __name__=='__main__':
    test()

