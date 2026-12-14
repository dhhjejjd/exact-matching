"""Finite checks of spanplay.md. Python 3. No third-party packages."""
from collections import Counter
from functools import lru_cache
from itertools import product


class Network:
    def __init__(self,n):
        self.base = self.n = n
        self.arcs = []

    def new(self):
        self.n += 1
        return self.n-1

    def route(self,u,v,b,h,red=0):
        if not h:
            self.arcs.append((u,v,red))
            return
        x = self.new()
        self.route(u,x,b,h-1,red)
        for _ in range(b):
            y = self.new()
            for _ in range(2):
                z = self.new()
                self.route(x,z,b,h-1)
                self.route(z,y,b,h-1)
            x = y
        self.route(x,v,b,h-1)

    def edges(self):
        return self.arcs+[(i,i,0) for i in range(self.base,self.n)]


def build(w,b,h):
    G = Network(3*w)
    mid = [G.new() for _ in range(w)]
    for c,i,j in product(range(w),range(3),range(3)):
        u,v = 3*c+i,3*c+j
        red = int(i==0 and c==j and c<2)
        if i==j==0:
            G.route(u,mid[c],b,h,red)
            G.route(mid[c],v,b,h)
        else:
            G.route(u,v,b,h,red)
    G.arcs.extend((mid[i],mid[(i+1)%w],0) for i in range(w))
    return G


def inspect(G):
    E = G.edges()
    assert len(set((i,j) for i,j,_ in E))==len(E)
    assert all(max(Counter(e[t] for e in E).values())<=3 for t in range(2))
    V = {0}
    for _ in range(2*G.n):
        old = len(V)
        for i,j,_ in E:
            if i in V or G.n+j in V:
                V.update((i,G.n+j))
        if len(V)==old:
            break
    assert len(V)==2*G.n


def direct(G):
    E = G.edges()
    adj = [[] for _ in range(G.n)]
    for i,j,r in E:
        adj[i].append((j,r))
    totals = Counter()
    used = set()
    def visit(R,C,F,z):
        if not R:
            totals[z] += 1
            if z==1:
                used.update(F)
            return
        i = min(R,key=lambda u:sum(v in C for v,_ in adj[u]))
        for j,r in adj[i]:
            if j in C:
                visit(R-{i},C-{j},F+[(i,j)],z+r)
    V = set(range(G.n))
    visit(V,V,[],0)
    assert set(totals)=={0,1,2} and len(used)==len(E)
    return totals


def routes(b,h):
    G = Network(2)
    G.route(0,1,b,h)
    adj = [[] for _ in range(G.n)]
    for i,(u,v,_) in enumerate(G.arcs):
        adj[u].append((i,v))
    @lru_cache(None)
    def go(x):
        if x==1:
            return [0]
        return [(1<<i)|s for i,y in adj[x] for s in go(y)]
    P = go(0)
    assert len(P)==len(set(P))==2**sum(b*(2*b+2)**i for i in range(h))
    assert all(p&1 for p in P)
    return P


def check_projection():
    # A vector in two different lifted spans with different paths
    # on an arc must have zero coefficient there. Test even when
    # other arc coefficients are unrestricted, over F3.
    paths = routes(2,1)
    def block(p,c):
        return tuple((c*((p>>i)&1))%3 for i in range(10))
    vectors = Counter()
    for p,q in product(paths,repeat=2):
        for a,b in product(range(3),repeat=2):
            if a or b:
                vectors[block(p,a)+block(q,b)] += 1
    assert max(vectors.values())==len(paths)
    print("projection multiplicities",dict(Counter(vectors.values())))


if __name__=="__main__":
    for w in (2,3,4):
        G = build(w,2,0)
        inspect(G)
        counts = direct(G)
        assert counts[1]==16*6**(w-2)+4**w//2
        print(w,dict(counts))
    inspect(build(3,2,1))
    for b,h in ((2,2),(3,1)):
        print(b,h,len(routes(b,h)))
    check_projection()
