"""Odd paths with prescribed alternating moments. Standard library only."""
from itertools import combinations
from collections import Counter


def path(x,y,d,n,used):
    # Base coordinates (private multiplier coefficient, endpoint offset).
    B = 4*d+2
    R = [(0,x),(0,0)]
    C = [(0,0),(0,y)]
    for s in range(1,d+1):
        i = 4*s-2
        D = (d+s)*B
        R += [(i,0),(i+1,0),(i+D+(s%2==0),0),(i+D+s%2,0)]
        C += [(i,0),(i+1,0),(i+D,0),(i+3,0)]
    edges = set()
    for i,c in enumerate(C):
        edges.add((R[i],c))
        edges.add((R[(i+1)%B],c))
    span = 0
    for s in range(1,d+1):
        h = span+(d+s)*B
        edges ^= {((a+h,b),(u+h,v)) for (a,b),(u,v) in edges}
        span += h
    edges.remove(((0,x),(0,0)))
    edges.remove(((0,0),(0,0)))
    edges.remove(((0,0),(0,y)))
    def label(side):
        forms = {e[side] for e in edges}
        g = n+1
        while any(a and g*a+b in used for a,b in forms):
            g += 1
        out = {z:g*z[0]+z[1] for z in forms}
        assert len(set(out.values()))==len(out)
        used.update(out.values())
        return out
    rows,cols = label(0),label(1)
    adj = {}
    for r,c in edges:
        i,j = rows[r],cols[c]
        adj.setdefault(i,[]).append(j)
        adj.setdefault(j,[]).append(i)
    P = [x]
    while P[-1]!=y:
        z, = [i for i in adj[P[-1]] if len(P)==1 or i!=P[-2]]
        P.append(z)
        assert len(P)<=len(adj)
    assert len(set(P))==len(P)==len(adj)==2*((B-2)*2**d+2)-2
    assert len(P)==len(edges)+1 and len(P)%4==2
    return P


def moments(P,d):
    # Each local edge goes from row to column, even when traversed backwards.
    for i in range(d+2):
        for j in range(d+2-i):
            def f(a,b):
                return a**i*b**j
            val = sum(f(a,b) if k%2==0 else -f(b,a)
                      for k,(a,b) in enumerate(zip(P,P[1:])))
            assert val==f(P[0],0)-f(0,0)+f(0,P[-1])


def enumerate_pm(vertices,edges):
    # Independent leaf-first enumeration on the actual expanded graph.
    adj = {x:set() for x in vertices}
    for a,b in edges:
        adj[a].add(b)
        adj[b].add(a)
    def visit(V):
        if not V:
            yield ()
            return
        x = min(V,key=lambda i:len(adj[i]&V))
        for y in adj[x]&V:
            for tail in visit(V-{x,y}):
                yield ((min(x,y),max(x,y)),)+tail
    yield from visit(set(vertices))


def signed(M,arrows):
    # Sign from inversion parity of flattened, oriented pairs.
    L = [i for a,b in M for i in ((a,b) if (a,b) in arrows else (b,a))]
    return (-1)**sum(a>b for a,b in combinations(L,2))


def compare(n,E,d):
    old = set(range(1,n+1))
    used = set(old)
    paths = {e:path(*e,d,n,used) for e in E}
    new = set()
    first = {}
    arrows = set()
    old_arrows = set()
    for (x,y),P in paths.items():
        moments(P,d)
        first[tuple(sorted(P[:2]))] = (x,y)
        if (x+2*y)%3:
            old_arrows.add((x,y))
        else:
            old_arrows.add((y,x))
        for k,(a,b) in enumerate(zip(P,P[1:])):
            arrows.add((b,a) if k==0 and (y,x) in old_arrows else (a,b))
            new.add(tuple(sorted((a,b))))
    before = {frozenset(M):signed(M,old_arrows) for M in enumerate_pm(old,E)}
    signs, costs, seen = set(),set(),Counter()
    for M in enumerate_pm(used,new):
        key = frozenset(first[e] for e in M if e in first)
        seen[key] += 1
        signs.add(before[key]*signed(M,arrows))
        costs.add(tuple(sum((a**i*b**j+a**j*b**i) for a,b in M)
                        for i in range(d+2) for j in range(d+2-i)))
    assert seen==Counter(before.keys()) and len(signs)<=1 and len(costs)<=1
    return len(before)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    for d in range(1,8):
        used = set(range(1,7))
        for x,y in combinations(range(1,7),2):
            moments(path(x,y,d,6,used),d)
        print("d",d,"vertices",len(used),"largest label",max(used))
    for n,E,d in [(4,list(combinations(range(1,5),2)),2),
                  (6,list(combinations(range(1,7),2)),1),
                  (6,[(i,j) for i in (1,2,3) for j in (4,5,6)],2)]:
        print("original vertices",n,"edges",len(E),"matchings",compare(n,E,d))

