"""Pin-resistant half-size reduction. Python 3.10+, NetworkX.
The core adapts livex.py. Switches use integer labels and streamed edges.
"""
from livex import counts
from collections import Counter, defaultdict
from itertools import combinations
from random import Random
import networkx as nx


def edge(x,y):
    return (min(x,y),max(x,y))


def core(n,E,k,b,delta):
    """E[(i,j)] for i<j is the input red bit. Return core, marks, shift, decoder and open links."""
    r = n//2
    assert n==2*r and n>=4 and 0<=k<=r
    assert all(0<=i<j<n and c in (0,1) for (i,j),c in E.items())
    h,g = (n-2).bit_length()+1,r+240*b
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
        for j,(a,v) in enumerate([(x,y),(x+2*y,y),(x+2*y+1,y),
                                   (x,y+2*x),(x,y+2*x+1)]):
            link(grid[t][j],grid[n*n+(a%n)*n+v%n][j])

    Q = (11*n*n-2*len(E)+2*n*g+2*n*h+2*k)//2+b*delta
    base,rem = divmod(Q,r*n)
    ends,openings = {},[]
    for i in range(r):
        for t in range(n):
            length = 1+base+int(i*n+t<rem)
            assert 2<=length<=200*b
            sides = []
            for j in (i,i+r):
                path = [node() for _ in range(length)]
                for x,y in zip([pads[j][t]]+path,path):
                    attach(x,y)
                ends[j,t] = path[-1]
                sides.append(path[:-1])
            openings.append((sides[0][0],sides[1][0]))
            for x,y in list(zip(*sides))[1:]:
                link(x,y)
    for i in range(n):
        for t in range(n):
            link(ends[i,t],ends[(i+1)%n,t])
    assert len(H)==2*(D+k+b*delta) and len(H)%4==0
    loose = {v for e in openings for v in e}
    assert all(H.degree(v)==3-(v in loose) and H.has_edge(v,f[v]) for v in H)
    return H,f,D,real,openings



def params(n,t):
    b,p = 2*t+8,8*n*n
    return b,p,64*b*p,4*p+1


def perm(n,W,i):
    """Left depth i+1 maps to right depth W-perm(i)."""
    p = 8*n*n
    a,j = divmod(i,p)
    cell,k = divmod(j,8)
    x,y = divmod(cell,n)
    if k<5:
        u,v = [(x,y),(x+2*y,y),(x+2*y+1,y),(x,y+2*x),(x,y+2*x+1)][k]
        return a*p+8*((u%n)*n+v%n)+k
    if k==5 and i+p<W:
        return i+p+1
    if k==6 and a:
        return i-p-1
    if k==7 and cell==0 and a in (0,4):
        return (4-a)*p+7
    if k in (6,7) and cell==1 and a==0:
        return 8+13-k
    return i


def attachments(n,b,p,W,opens):
    # Special identity rungs in the hub. A leaf uses the same indices.
    return {W//2+8*j+7:e for j,e in enumerate(opens)} | {
        W//2+p*l+8*j+7:l for l in range(1,b) for j in range(n*n)}


def edges(H,f,n,b,p,W,opens):
    # Output undirected edges (u,v, mark-at-u, mark-at-v).
    for u,v in H.edges:
        yield u,v,f[u]==v,f[v]==u
    ports = attachments(n,b,p,W,opens)
    q = len(H)
    for l in range(b):
        z = q+2*W*l
        yield z,z+W,True,True
        yield z+W-1,z+2*W-1,False,False
        for i in range(W):
            if i:
                for v in (z+i,z+W+i):
                    yield v,v-1,True,False
            x,y = z+i,z+2*W-1-perm(n,W,i)
            if i in ports:
                a = ports[i]
                if l==0:
                    u,v = (q+2*W*a+2*W-1-i,q+2*W*a+i) if isinstance(a,int) else a
                    yield x,u,False,False
                    yield y,v,False,False
                    continue
                if l==a:
                    continue
            yield x,y,False,False


def audit(n,t,k,E,stream=False):
    b,p,W,delta = params(n,t)
    H,f,D,real,opens = core(n,E,k,b,delta)
    N = len(H)+2*b*W
    assert N%4==0 and N//2==D+k+b*(W+delta)
    assert D+n//2<=17*b*p
    roots = sorted(v for v in H if f[f[v]]==v)
    labels = {v:i for i,v in enumerate(roots)}
    saved = {v:(i,1) for v,i in labels.items()}
    def trace(x):
        trail = []
        while x not in saved:
            trail.append(x)
            x = f[x]
        i,d = saved[x]
        for v in reversed(trail):
            d += 1
            saved[v] = i,d
        return i,d
    opts = defaultdict(Counter)
    longest = [0]*n
    for x,y in H.edges:
        if f[x]==y or f[y]==x:
            continue
        i,a = trace(x)
        j,c = trace(y)
        assert i!=j
        longest[i] = max(longest[i],a)
        longest[j] = max(longest[j],c)
        opts[edge(i,j)][a+c] += 1
    assert len(opts)==n*(n-1)//2
    for v in roots:
        if v<f[v]:
            opts[edge(labels[v],labels[f[v]])][0] += 1
    for x,y in opens:
        i,a = trace(x)
        j,c = trace(y)
        assert f[roots[i]]==roots[j]
    # Safe independent upper bound from maximum available root depths.
    for (i,j),dist in opts.items():
        for w in list(dist):
            if w+sum(longest)-longest[i]-longest[j]<D:
                del dist[w]
    actual = counts(n,opts)
    goal = counts(n,{e:Counter({r:1}) for e,r in E.items()})
    assert {w-D:v for w,v in actual.items() if w>=D}==goal
    ports = attachments(n,b,p,W,opens)
    assert len(ports)==len(opens)+(b-1)*n*n
    assert all(perm(n,W,i)==i for i in ports)
    image = [perm(n,W,i) for i in range(W)]
    assert sorted(image)==list(range(W)) and image[0]==0
    wt = Counter(W+1+i-j for i,j in enumerate(image) if i not in ports)
    assert max(wt)==W+delta and wt[W+delta]==1
    assert min(wt)>=W-4*p and wt[W+1] and wt[W+2]
    assert max(w for w in wt if w!=W+delta)<=W+2*p
    assert (b+1)*(W-4*p)>N//2+n//2
    assert 2*(t+3)*W+D+n//2<N//2<2*(b-t-3)*W
    for pins in range(t+1):
        z = t+1-pins
        assert 2*(pins+3)*W+D+n//2+z*(W+2)<N//2
        assert 2*(b-pins-3-z)*W+z*(W+1)>N//2
    if stream:
        deg,marks = bytearray(N),bytearray(N)
        for x,y,a,c in edges(H,f,n,b,p,W,opens):
            assert x!=y
            deg[x]+=1
            deg[y]+=1
            marks[x]+=a
            marks[y]+=c
        assert min(deg)==max(deg)==3 and min(marks)==max(marks)==1
    return N


if __name__=='__main__':
    rng = Random(47)
    for n,t in [(4,1),(4,3),(6,2),(8,1)]:
        E = {e:rng.randrange(2) for e in combinations(range(n),2) if rng.random()<.6}
        print(n,t,audit(n,t,n//4,E,stream=(n,t)==(4,1)))

