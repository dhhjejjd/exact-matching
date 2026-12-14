"""Finite audit for rigid.md. Python 3.10+, SymPy 1.14."""
from functools import cache
from itertools import combinations
from collections import Counter
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form


def audit(t):
    k = 2*t-1
    n = 4*k
    blocks = [range(4*i,4*i+4) for i in range(k)]
    edges = {}
    joins = []
    for i,B in enumerate(blocks):
        edges.update(dict.fromkeys(combinations(B,2),0))
        J = [tuple(sorted((a,b))) for a in B for b in blocks[(i+1)%k]]
        joins.append(J)
        edges.update(dict.fromkeys(J,1))
    shortcuts = [(8*i,8*i+8) for i in range(t-1)]
    edges.update(dict.fromkeys(shortcuts,0))
    adj = [[] for _ in range(n)]
    for a,b in edges:
        adj[a].append(b)
        adj[b].append(a)

    @cache
    def dp(mask):
        if not mask:
            return 0,n
        a = (mask & -mask).bit_length()-1
        best = [n,n]
        for b in adj[a]:
            if mask >> b & 1:
                w = edges[a,b]
                for p,c in enumerate(dp(mask ^ (1<<a) ^ (1<<b))):
                    best[p^w] = min(best[p^w], c+w)
        return tuple(best)

    assert dp((1<<n)-1) == (0,t)
    dp.cache_clear()

    def complete(chosen):
        used = {x for e in chosen for x in e}
        assert len(used)==2*len(chosen)
        out = list(chosen)
        for B in blocks:
            free = [v for v in B if v not in used]
            out.extend(zip(free[::2],free[1::2]))
        assert sorted(v for e in out for v in e)==list(range(n))
        assert all(e in edges for e in out)
        return Counter(out)

    M = complete([])
    rows = []
    covered = set()

    def include(F):
        cost = sum(edges[e] for e in F)
        assert cost in (0,2,t)
        if cost <= 2:
            covered.update(F)
        rows.append([F[e]-M[e] for e in edges])

    for B in blocks:
        for v in B[1:]:
            include(complete([(B[0],v)]))
    for J in joins:
        for e,f in combinations(J,2):
            if set(e).isdisjoint(f):
                include(complete([e,f]))
    for a,b in shortcuts:
        include(complete([(a,b),(a+1,a+4),(a+5,b+1)]))
    assert covered==set(edges)
    lap = shortcuts[::2]+[(1,n-4)]
    for a,b in shortcuts[1::2]:
        lap.extend([(a+1,a+4),(a+5,b+1)])
    include(complete(lap))

    # Construct an odd return directly in the transition graph.
    start = 0
    prev = {start:None}
    queue = [start]
    for a in queue:
        for b in adj[a]:
            e = tuple(sorted((a,b)))
            if not edges[e] and not M[e] and b^1 not in prev:
                prev[b^1] = a
                queue.append(b^1)
    D = Counter()
    def arc(a,v):
        e = tuple(sorted((a,v^1)))
        assert e in edges and not M[e]
        D[e] += 1
        D[v&~1,(v&~1)+1] -= 1
    v = n-4
    arc(v,start)
    while v != start:
        arc(prev[v],v)
        v = prev[v]
    assert sum(D[e]*edges[e] for e in edges)==1
    H = hermite_normal_form(Matrix(rows).T)
    assert H.cols == len(edges)-n
    d = Matrix([D[e] for e in edges])
    assert hermite_normal_form(H.row_join(d))==H
    print(t,n,len(edges),H.cols,'OK')


if __name__ == '__main__':
    for t in (5,7,9):
        audit(t)


