"""Exact checks for the signed cycles and the two directed rings."""
from collections import defaultdict
from math import isqrt


def check_cycle(edges, m):
    assert m % 2 == 0 and len(edges) == 2*m
    plus = {i:j for (i,j),v in edges.items() if v == 1}
    back = {j:i for (i,j),v in edges.items() if v == -1}
    assert len(plus) == len(back) == m
    assert set(plus.values()) == set(back) and set(back.values()) == set(plus)
    start = x = min(plus)
    seen = set()
    while x not in seen:
        seen.add(x)
        x = back[plus[x]]
    assert x == start and len(seen) == m


def construct(d):
    assert d >= 1
    B = 4*d
    rows = list(range(B))
    cols = list(range(B))
    for s in range(1,d+1):
        i = 4*(s-1)
        delta = (d+s)*B
        rows[i+2:i+4] = [i+delta+(s%2 == 0), i+delta+(s%2 == 1)]
        cols[i+2] = i+delta
    edges = {}
    for i,c in enumerate(cols):
        edges[rows[i],c] = 1
        edges[rows[(i+1)%B],c] = -1
    check_cycle(edges,B)
    span = 0
    for s in range(1,d+1):
        shift = span+(d+s)*B
        new = dict(edges)
        for (i,j),v in edges.items():
            key = i+shift,j+shift
            if key in new:
                assert new.pop(key) == v
            else:
                new[key] = -v
        span += shift
        edges = new
        check_cycle(edges,(B-2)*2**s+2)
    return edges, span+(2*d+1)*B


def check(d):
    edges,L = construct(d)
    assert all(0 <= min(i,j) <= max(i,j) < L for i,j in edges)
    for a in range(d+2):
        for b in range(d+2-a):
            assert sum(v*i**a*j**b for (i,j),v in edges.items()) == 0
    for a in range(d):
        totals = defaultdict(int)
        for (i,j),v in edges.items():
            totals[i-j] += v*i**a
        assert not any(totals.values())
    p = isqrt(L-1)+1
    m = len(edges)//2
    n = m+2*p*(p-1)
    k = (p+1)*(p-1)
    assert n >= L and m >= p-1
    # u and v are flows on the positive and negative rings.
    hits = [(u,v) for u in range(p) for v in range(p)
            if u+v <= m and p*u == (p+1)*v]
    assert hits == [(0,0)]
    assert k-(p+1)*(p-1) == 0 and k+p*(p-1) <= n
    print(d,m,n,k)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print("d cycle_rows host_rows target")
    for degree in range(1,10):
        check(degree)

