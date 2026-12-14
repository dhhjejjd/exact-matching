"""Target slices. Python 3.10+, NetworkX 3.x. Simple graphs on 0..n-1.
The fast implementation is for bipartite graphs. Small general graphs
can be audited using explicit lists of matchings instead.
"""
from itertools import combinations
from math import gcd
from random import Random
import networkx as nx


def dot(c,M):
    return sum(c[i] for i in M)


def bez(a,b):
    if not b:
        return abs(a), (1 if a>=0 else -1),0
    g,x,y = bez(b,a%b)
    return g,y,x-(a//b)*y


def in_lattice(x,y,rows):
    g=h=0
    for a,b in rows:
        g,p,q = bez(g,a)
        h = p*h+q*b
    if (not g and x) or (g and x%g):
        return False
    if g:
        y -= h*(x//g)
    d = gcd(*(b-(a//g)*h if g else b for a,b in rows))
    return y%d==0 if d else y==0


def cut(k,w,f,minimum,rows):
    # Each line (a,b,c) means a*x+b*y >= c.
    def point(a,b):
        M = minimum([a*x+b*y for x,y in zip(w,f)])
        return dot(w,M),dot(f,M)
    base = point(1,0)
    hi = point(-1,0)[0]
    if not base[0]<=k<=hi:
        return None
    lines = [(1,0,base[0]),(-1,0,-hi)]
    big = 1+sum(map(abs,f))
    for s in (1,-1):
        todo = [(point(big,s),point(-big,s))]
        while todo:
            P,Q = todo.pop()
            if P[0]==Q[0]:
                lines.append((0,s,s*P[1]))
                continue
            a,b = s*(P[1]-Q[1]),s*(Q[0]-P[0])
            c = a*P[0]+b*P[1]
            R = point(a,b)
            if a*R[0]+b*R[1]<c:
                todo.extend([(P,R),(R,Q)])
            else:
                lines.append((a,b,c))
    ys = [y for y in range(sum(min(0,v) for v in f),1+sum(max(0,v) for v in f))
          if all(a*k+b*y>=c for a,b,c in lines)
          and in_lattice(k-base[0],y-base[1],rows)]
    if not ys:
        return None
    tight = [(a,b) for a,b,c in lines if all(a*k+b*y==c for y in ys)]
    return [sum(a*x+b*y for a,b in tight) for x,y in zip(w,f)]


def bipartite(n,E,w,k,stats):
    """Return surviving edge IDs, or None for a certified rejection."""
    index = {tuple(sorted(e)):i for i,e in enumerate(E)}
    assert len(index)==len(E)
    active = set(range(len(E)))
    def minimum(c):
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_weighted_edges_from((*E[i],c[i]) for i in active)
        assert nx.is_bipartite(G)
        M = nx.min_weight_matching(G)
        return {index[tuple(sorted(e))] for e in M} if 2*len(M)==n else None

    def restrict(c,layers=False):
        # Orient all edges left to right and add reverse arcs of M.
        # A shortest reduced-cost test on alternating arcs finds optimal support.
        M = minimum(c)
        if M is None:
            return None
        G = nx.Graph()
        G.add_edges_from(E[i] for i in active)
        side = nx.bipartite.color(G)
        D = nx.DiGraph()
        arcs = {}
        for i in active:
            a,b = E[i]
            if side[a]:
                a,b = b,a
            if i in M:
                a,b = b,a
            arcs[i] = a,b
            D.add_edge(a,b,weight=-c[i] if i in M else c[i])
        dist = dict(nx.floyd_warshall(D))
        delta = {i:0 if i in M else c[i]+dist[b][a] for i,(a,b) in arcs.items()}
        if layers:
            return {d:[int(delta.get(i)==d) for i in range(len(E))]
                    for d in sorted(set(delta.values()))}
        return {i for i in active if delta[i]==0}

    active = restrict([0]*len(E))
    if active is None:
        return None
    if stats is None:
        stats = list(restrict(w,layers=True).values())
    while True:
        G = nx.Graph()
        G.add_edges_from(E[i] for i in active)
        cycles = [[index[tuple(sorted(e))] for e in zip(C,C[1:]+C[:1])]
                  for C in nx.cycle_basis(G)]
        for f in stats:
            rows = [tuple(dot(c,C[::2])-dot(c,C[1::2]) for c in (w,f)) for C in cycles]
            obj = cut(k,w,f,minimum,rows)
            if obj is None:
                return None
            sub = restrict(obj)
            if sub!=active:
                active = sub
                break
        else:
            return active


def enumerate_pm(E,S):
    if not S:
        yield frozenset()
        return
    v = min(S)
    for i,(a,b) in enumerate(E):
        if a==v and b in S:
            for M in enumerate_pm(E,S-{a,b}):
                yield M|{i}


def explicit(P,w,k,stats):
    if not P:
        return set()
    while True:
        for f in stats:
            A = next(iter(P))
            rows = [(dot(w,M)-dot(w,A),dot(f,M)-dot(f,A)) for M in P]
            obj = cut(k,w,f,lambda c:min(P,key=lambda M:dot(c,M)),rows)
            if obj is None:
                return set()
            b = min(dot(obj,M) for M in P)
            Q = {M for M in P if dot(obj,M)==b}
            if P!=Q:
                P = Q
                break
        else:
            return P


def audit():
    rng = Random(196)
    for i in range(120):
        n = 8
        E = [(a,b) for a,b in combinations(range(n),2)
             if (i%2 or a<4<=b) and (rng.random()<.7 or b==a+4)]
        P = set(enumerate_pm(E,set(range(n))))
        w = [rng.randrange(2) for e in E]
        stats = [[rng.randrange(-2,3) for e in E] for _ in range(3)]
        for k in range(5):
            Q = explicit(P,w,k,stats)
            assert {M for M in P if dot(w,M)==k}<=Q
            assert explicit(P,w,k,stats[::-1])==Q
            if not i%2:
                A = bipartite(n,E,w,k,stats)
                assert (A is None)==(not Q)
                if Q:
                    assert A==set.union(set(),*Q)
    print('600 target tests, order reversal and bipartite comparison OK')


if __name__=='__main__':
    audit()

def cascade(h):
    t,q = h+2,h+2
    d = t+2
    b = 2*q+2
    E,w,f,g = [],[],[],[]
    def add(i,j,r,x=0,y=0):
        E.append((2*i,2*j+1))
        w.append(r)
        f.append(x)
        g.append(y)
    add(0,0,0)
    size = 1
    for gain,count in ((1,t),(d,t),(d*d,b)):
        length = max(2,gain)
        for _ in range(count):
            add(0,size,0)
            add(size,0,0)
            for j in range(length):
                add(size+j,size+j,0)
                add(size+j,size+(j+1)%length,int(j<gain),
                    int(j==0 and gain==1),int(j==0 and gain==d))
            size += length
    k = q*d*d+(t+1)*d
    A = bipartite(2*size,E,w,k,[f])
    assert A and all(not f[i] for i in A)
    assert bipartite(2*size,E,w,k,[g])==set(range(len(E)))
    assert bipartite(2*size,E,w,k,[g,f]) is None
    assert bipartite(2*size,E,w,k,None) is None
    print('cascade:',2*size,'vertices, rejected target',k)


if __name__=='__main__':
    cascade(0)

    # Individual layers stall, their normalized sum detects the gap.
    E,w,total = [],[],[]
    j = 0
    for g in [5,7,8]:
        for i in range(g):
            E.extend([(2*(j+i),2*(j+i)+1),(2*(j+i),2*(j+(i+1)%g)+1)])
            w.extend([0,1])
            total.extend([0,int(i==0)])
        j += g
    assert bipartite(2*j,E,w,9,None)==set(range(len(E)))
    assert bipartite(2*j,E,w,9,[total]) is None
    print('layer obstruction and combined rejection OK')

