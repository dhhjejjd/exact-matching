"""Small exact audits for signed.md. Python 3.10+, no dependencies.
Each edge row is (a,b,left sign,right sign,capacity,cost,label).
Enumeration substitutes for the initial LP. Labels here are cyclic.
"""
from itertools import product
from random import Random
import networkx as nx


def image(n,E,x):
    b = [0]*n
    for (a,v,s,t,*_),q in zip(E,x):
        b[a] += s*q
        b[v] += t*q
    return tuple(b)


def split(n,E,F):
    # Edges of the small Euler multigraph retain distinct occurrence IDs.
    adj = [[] for _ in range(n)]
    base,active = [],set()
    for i,(a,v,s,t,u,*_) in enumerate(E):
        q = F[i]
        assert 0<=q<=2*u
        k = (1 if q%2 else 2) if 0<q<2*u else 0
        base.append((q-k)//2)
        for j in range(k):
            active.add((i,j))
            adj[a].append(((i,j),v,s,t))
            adj[v].append(((i,j),a,t,s))
    X,Y = base[:],base[:]
    for start in range(n):
        stack = [(start,None)]
        tour = []
        while stack:
            a,row = stack[-1]
            if adj[a]:
                key,v,s,t = adj[a].pop()
                if key in active:
                    active.remove(key)
                    stack.append((v,(key[0],s,t)))
            else:
                stack.pop()
                if row:
                    tour.append(row)
        wanted = 1
        for i,s,t in reversed(tour):
            sign = wanted*s
            (X if sign==1 else Y)[i] += 1
            wanted = -sign*t
        if wanted!=1:
            return None
    assert not active and image(n,E,X)==image(n,E,Y)
    assert all(x+y==q and max(x,y)<=e[4] for x,y,q,e in zip(X,Y,F,E))
    return tuple(X),tuple(Y)


def solve(n,E,M,p):
    out = {}
    for i,(a,v,s,t,u,c,z) in enumerate(E):
        for d in (1,-1):
            if not 0<=M[i]+d<=u:
                continue
            for A,B in [((a,d*s),(v,-d*t)),((v,d*t),(a,-d*s))]:
                out.setdefault(A,[]).append((B,i,d,c*d,z*d))
    best = None
    for r in out:
        dp = {r:{0:(0,())}}
        for _ in range(2*n):
            nxt = {}
            for a,table in dp.items():
                for v,i,d,c,z in out.get(a,[]):
                    T = nxt.setdefault(v,{})
                    for g,(w,path) in table.items():
                        h = (g+z)%p
                        if h not in T or w+c<T[h][0]:
                            T[h] = (w+c,path+((v,i,d),))
                            if len(T)>2:
                                del T[max(T,key=lambda j:T[j][0])]
            dp = nxt
            for g,(w,path) in dp.get(r,{}).items():
                assert w>=0
                if g and (best is None or w<best[0]):
                    best = w,r,path
    if best is None:
        return None
    w,r,path = best
    states,trail = [r],[]
    for v,i,d in path:
        trail.append((i,d))
        if v not in states:
            states.append(v)
            continue
        k = states.index(v)
        if sum(E[j][6]*delta for j,delta in trail[k:])%p:
            F = [2*x for x in M]
            for j,delta in trail[k:]:
                F[j] += delta
            pair = split(n,E,F)
            if not pair:
                raise Obstruction(F)
            for X in pair:
                if sum(e[6]*(x-y) for e,x,y in zip(E,X,M))%p:
                    assert sum(e[5]*(x-y) for e,x,y in zip(E,X,M))==w
                    return X
            raise AssertionError()
        states,trail = states[:k+1],trail[:k]
    raise AssertionError()


class Obstruction(Exception):
    """A failed split is not a certificate of integer infeasibility."""


def best(b,E,p):
    """Return [] or [minimum] or [minimum, cheapest different sum].
    Input assumes two signed endpoints per column, parallel edges allowed.
    """
    n = len(b)
    H = nx.MultiDiGraph()
    for v,h in enumerate(b):
        for d in (-1,1):
            H.add_node((v,d),demand=-d*h)
    for i,(a,v,s,t,u,c,z) in enumerate(E):
        H.add_edge((a,s),(v,-t),key=2*i,capacity=u,weight=c)
        H.add_edge((v,t),(a,-s),key=2*i+1,capacity=u,weight=c)
    try:
        opt,flow = nx.capacity_scaling(H)
    except nx.NetworkXUnfeasible:
        return []
    F = [flow[a,s][v,-t][2*i]+flow[v,t][a,-s][2*i+1]
         for i,(a,v,s,t,*_) in enumerate(E)]
    pair = split(n,E,F)
    if not pair:
        raise Obstruction(F)
    M = pair[0]
    assert image(n,E,M)==tuple(b) and 2*sum(e[5]*x for e,x in zip(E,M))==opt
    X = solve(n,E,M,p)
    return [M] if X is None else [M,X]


def audit():
    rng = Random(381)
    counts = [0,0,0]
    for t in range(360):
        n = rng.randrange(1,5)
        E = []
        for i in range(rng.randrange(2,6)):
            s,h = rng.choice([-1,1]),rng.choice([-1,1])
            if t%3==1:
                h = -s
            u = 2 if t%3==0 else rng.randint(1,2)
            E.append((rng.randrange(n),rng.randrange(n),s,h,u,
                      rng.randint(-5,5),rng.randrange(11)))
        b = image(n,E,[rng.randrange(0,e[4]+1,2 if t%3==0 else 1) for e in E])
        pts = {x for x in product(*(range(e[4]+1) for e in E)) if image(n,E,x)==b}
        sums = {tuple(a+b for a,b in zip(x,y)) for x in pts for y in pts}
        integral = True
        for F in product(*(range(2*e[4]+1) for e in E)):
            if image(n,E,F)!=tuple(2*v for v in b):
                continue
            ok = split(n,E,F) is not None
            assert ok==(F in sums)
            counts[0]+=1
            integral &= ok
        if not integral:
            assert t%3==2
            counts[1]+=1
            continue
        cost = lambda x:sum(v*e[5] for v,e in zip(x,E))
        M = min(pts,key=cost)
        for p in (2,5,2**67+1):
            value = lambda x:sum(v*e[6] for v,e in zip(x,E))%p
            res = best(b,E,p)
            assert res[0] in pts and cost(res[0])==cost(M)
            M = res[0]
            X = res[1] if len(res)>1 else None
            goal = min((cost(x) for x in pts if value(x)!=value(M)),default=None)
            assert (X is None and goal is None) or (
                X in pts and value(X)!=value(M) and cost(X)==goal)
            counts[2]+=1
    U = 2**100
    E = [(0,0,1,1,U,1,1),(0,0,1,1,U,0,0)]
    assert best([2*U],E,2)==[(0,U),(1,U-1)]
    assert best([2*U+2*U+2],E,2)==[]
    try:
        best([1],[(0,0,1,1,1,0,0)],2)
    except Obstruction:
        pass
    else:
        raise AssertionError("missed obstruction")
    print('doubled points, nonintegral instances, optimization tests:',counts)


if __name__=='__main__':
    audit()

