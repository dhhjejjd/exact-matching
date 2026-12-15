"""Full-support expander construction, Python 3.10+ and NetworkX."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from random import Random
import networkx as nx


def edge(x,y):
    return (min(x,y),max(x,y))


def build(n,E,k):
    """E[(i,j)] for i<j is the input red bit. Return H, marks, shift, decoder."""
    r = n//2
    assert n==2*r and n>=4 and 0<=k<=r
    assert all(0<=i<j<n and c in (0,1) for (i,j),c in E.items())
    h,g = (n-2).bit_length()+1,r+50
    H,f = nx.Graph(),{}
    def node():
        x = len(H)
        H.add_node(x)
        return x
    def link(x,y):
        assert x!=y and not H.has_edge(x,y)
        H.add_edge(x,y)
    def attach(x,y):
        link(x,y)
        assert y not in f
        f[y] = x
    incoming = [[] for _ in range(n)]
    def spare(i,x,avoid=None):
        j = (i+1)%n
        if j==avoid:
            j = (i+2)%n
        incoming[j].append(x)
        return j
    ports,real,tail = {},{},[]
    extra = (sum(E.values())+k)%2
    for i in range(n):
        guard = [node() for _ in range(g)]
        tail.append(guard[0])
        row = [node()]
        for x,y in zip(guard,guard[1:]+row):
            attach(x,y)
            spare(i,x)
        for _ in range(h-1):
            nxt = []
            for x in row:
                for _ in range(2):
                    y = node()
                    attach(x,y)
                    nxt.append(y)
            row = nxt
        nbr = [j for j in range(n) if edge(i,j) in E]
        for t,x in enumerate(row):
            avoid = None
            if t<len(nbr):
                j = nbr[t]
                if i<j and E[i,j]:
                    y = node()
                    attach(x,y)
                    ports[i,j] = y
                    spare(i,y,j)
                else:
                    ports[i,j] = x
                    avoid = j
            else:
                avoid = spare(i,x)
            if i==0 and t==len(row)-1 and extra:
                assert t>=len(nbr)
                y = node()
                attach(x,y)
                first = spare(i,y)
                spare(i,y,first)
            else:
                spare(i,x,avoid)
    for i,j in E:
        e = edge(ports[i,j],ports[j,i])
        link(*e)
        real[e] = (i,j)

    top,grid,pads = [],[],[]
    D = n*(g+h)
    for i in range(n):
        aux = [node() for _ in range(n-1+len(incoming[i])+n)]
        top.append(aux[:n-1])
        for v,x in zip(incoming[i],aux[n-1:]):
            link(v,x)
        pads.append(aux[-n:])
        chain = []
        for j in range(2*n):
            chain.extend(aux[j::2*n])
            five = [node() for _ in range(5)]
            grid.append(five)
            chain.extend(five)
        for x,y in zip(chain,chain[1:]+[tail[i]]):
            attach(x,y)
        D += len(chain)
    for i in range(n):
        if i<r:
            x,y = top[i][0],top[i+r][0]
            link(x,y)
            f[x],f[y] = y,x
        for j in range(i+1,n):
            link(top[i][j-i-1],top[j][n-j+i-1])
    for t in range(n*n):
        x,y = divmod(t,n)
        for j,(a,b) in enumerate([(x,y),(x+2*y,y),(x+2*y+1,y),
                                   (x,y+2*x),(x,y+2*x+1)]):
            link(grid[t][j],grid[n*n+(a%n)*n+b%n][j])

    Q = (11*n*n-2*len(E)+2*n*g+2*n*h+2*k)//2
    base,rem = divmod(Q,r*n)
    ends = {}
    for i in range(r):
        for t in range(n):
            length = 1+base+int(i*n+t<rem)
            assert length<=42
            sides = []
            for j in (i,i+r):
                path = [node() for _ in range(length)]
                for x,y in zip([pads[j][t]]+path,path):
                    attach(x,y)
                ends[j,t] = path[-1]
                sides.append(path[:-1])
            for x,y in zip(*sides):
                link(x,y)
    for i in range(n):
        for t in range(n):
            link(ends[i,t],ends[(i+1)%n,t])
    assert len(H)==2*(D+k) and len(H)%4==0
    assert all(H.degree(v)==3 and H.has_edge(v,f[v]) for v in H)
    return H,f,D,real


def counts(n,options):
    @lru_cache(None)
    def dp(V):
        if not V:
            return Counter({0:1})
        x = min(V)
        out = Counter()
        for y in V-{x}:
            if (x,y) in options:
                for b,m in dp(V-{x,y}).items():
                    for a,l in options[x,y].items():
                        out[a+b] += m*l
        return out
    return dp(frozenset(range(n)))


def audit(n,E,k,check_cut):
    H,f,D,real = build(n,E,k)
    if check_cut:
        assert nx.is_connected(H)
        assert nx.node_connectivity(H)==3
    roots = sorted(x for x in H if f[f[x]]==x)
    assert len(roots)==n
    root,depth = {},{}
    for v in H:
        x,d = v,1
        while x not in roots:
            x,d = f[x],d+1
            assert d<=len(H)
        root[v],depth[v] = roots.index(x),d
    opts = defaultdict(Counter)
    choices = defaultdict(list)
    for x,y in H.edges:
        if f[x]==y or f[y]==x:
            continue
        i,j = root[x],root[y]
        assert i!=j
        opts[edge(i,j)][depth[x]+depth[y]] += 1
        choices[edge(i,j)].append((x,y))
    assert len(choices)==n*(n-1)//2
    mate = {i:root[f[x]] for i,x in enumerate(roots)}
    for i in range(n):
        if i<mate[i]:
            opts[i,mate[i]][0] += 1
    # Construct actual single cycles and check marks and edge coverage.
    covered = set()
    for (i,j),links in choices.items():
        for xy in links:
            cycle = set()
            pairs = [xy]
            if mate[i]!=j:
                pairs.append(choices[edge(mate[i],mate[j])][0])
            for x,y in pairs:
                cycle.add(edge(x,y))
                for z in (x,y):
                    while True:
                        cycle.add(edge(z,f[z]))
                        if z in roots:
                            break
                        z = f[z]
            F = defaultdict(list)
            for x,y in cycle:
                F[x].append(y)
                F[y].append(x)
            assert all(len(N)==2 and f[v] in N for v,N in F.items())
            first = next(iter(F))
            prev,cur = first,F[first][0]
            size = 1
            while cur!=first:
                a,b = F[cur]
                prev,cur = cur,(a if a!=prev else b)
                size += 1
            assert size==len(F)
            covered.update(cycle)
    assert covered=={edge(x,y) for x,y in H.edges}
    goal = counts(n,{e:Counter({b:1}) for e,b in E.items()})
    actual = counts(n,opts)
    assert {w-D:c for w,c in actual.items() if w>=D}==goal
    assert {edge(root[x],root[y]) for x,y in real}==set(E)
    return len(H)


if __name__=='__main__':
    rng = Random(913)
    for n in (4,6,8,10):
        sizes = []
        for rep in range(5):
            E = {e:rng.randrange(2) for e in combinations(range(n),2)
                 if rng.random()<rep/4}
            sizes.append(audit(n,E,rep%(n//2+1),n==4 and rep==0))
        print(n,sizes)

