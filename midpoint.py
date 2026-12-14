"""Midpoint reduction and separate gain-two example. Python 3.
Call reduce_em(m,edges,target,k) to obtain n, edges, red edge IDs, target.
The tests use ports.py for independent perfect matching enumeration.
"""
from collections import Counter


class Graph:
    def __init__(self,n):
        self.n,self.E,self.W = n,[],[]

    def fresh(self,t):
        self.n += t
        return list(range(self.n-t,self.n))

    def edge(self,u,v,w=0):
        self.E.append((u,v))
        self.W.append(w)

    def expand(self):
        n,E,R = self.n,[],set()
        for (u,v),w in zip(self.E,self.W):
            path = [u,*range(n,n+2*w),v]
            n += 2*w
            R.update(range(len(E),len(E)+2*w,2))
            E.extend(zip(path,path[1:]))
        return n,E,R


def weighted(m,edges,target,k):
    """Simple input on 0..m-1, edge triples (u,v,red_bit)."""
    assert m>=2 and m%2==0 and 0<=target<=m//2 and k>=4 and k%2==0
    q,h = 2*m,(5*k-2)//2
    G = Graph(2*m*k)
    inc = [[] for _ in range(m)]
    for e,(u,v,z) in enumerate(edges):
        inc[u].append((z,e))
        inc[v].append((0,e))
    ports = {}
    for j in range(m):
        s = 2*k*j
        for i in range(2*k):
            w = 0 if i%2==0 else q
            if i in (1,2*k-1):
                w = (2*k+int(j==0 and i==2*k-1))*q
            G.edge(s+i,s+(i+1)%(2*k),w)
        G.edge(s+2,(s+2*k)%(2*m*k),(h-int(j<target))*q)
        for i in range(1,k-1):
            G.edge(s+2*i-1,s+2*i+2)
        prev = s+2*k-3
        charged = False
        for z,e in sorted(inc[j]):
            a,b = G.fresh(2)
            G.edge(prev,a,q if z and not charged else 0)
            G.edge(a,b)
            charged = charged or z
            ports[j,e] = prev = b
    for e,(u,v,z) in enumerate(edges):
        G.edge(ports[u,e],ports[v,e],1)
    for j in range(0,m,2):
        G.edge(2*k*(j+1)-1,2*k*(j+2)-1,1)
    return G,m*h*q+m


def reduce_em(m,edges,target,k=4):
    G,H = weighted(m,edges,target,k)
    return (*G.expand(),H)


def squares(m,k):
    assert m>=3 and k>=3 and m%2 and k%2
    G = Graph(2*m*k)
    for j in range(m):
        s = j*2*k
        for i in range(2*k):
            G.edge(s+i,s+(i+1)%(2*k),int(i in (1,2*k-1)))
        G.edge(s+2,(s+2*k)%(2*m*k),k-1)
        for i in range(1,k):
            a,b,c,d = G.fresh(4)
            G.edge(a,b)
            G.edge(b,c,1)
            G.edge(c,d)
            G.edge(d,a,1)
            G.edge(s+2*i-1,a,int(i==1))
            G.edge(b,s+min(2*i+2,2*k-1))
    return G,m*k


def check(G,H,m,k,want,small=False):
    from ports import matchings
    n,E,R = G.expand()
    assert max(Counter(x for e in E for x in e).values())<=3
    assert len(set(map(frozenset,E)))==len(E)
    # Enumerate on the weighted skeleton. Check the path transfer separately.
    C = Counter()
    for F in matchings(G.n,G.E):
        w = sum(G.W[i] for i in F)
        C[w] += 1
        if w==0:
            A = F
        if w==2*H:
            B = F
    assert min(C)==0 and max(C)==2*H and C[0]==C[2*H]==1
    assert C[H]==want
    for F in matchings(G.n,G.E):
        if sum(G.W[i] for i in F)==H:
            assert set(range(2*m*k)) <= {x for i in F-(A|B) for x in G.E[i]}
    if small:
        assert set(C)==set(range(0,2*H+1,2))|{H}
        assert Counter(len(F&R) for F in matchings(n,E))==C
    return sum(C.values())


if __name__=="__main__":
    from itertools import combinations
    from ports import matchings
    # Direct enumeration of all path states for every weight used below.
    for w in range(74):
        g = Graph(2)
        g.edge(0,1,w)
        n,E,R = g.expand()
        for S,want in [(set(),[w]),({0,1},[0]),({0},[]),({1},[])]:
            # Relabel retained vertices and discard incident edges.
            V = {x:j for j,x in enumerate(sorted(set(range(n))-S))}
            ids = [i for i,e in enumerate(E) if S.isdisjoint(e)]
            graph = [(V[E[i][0]],V[E[i][1]]) for i in ids]
            assert [sum(ids[i] in R for i in F) for F in matchings(len(V),graph)]==want
    total = 0
    cases = []
    for m in (2,4):
        for mask in range(2**(m*(m-1)//2)):
            edges = [(u,v,mask>>i&1) for i,(u,v) in enumerate(combinations(range(m),2))]
            for t in range(m//2+1):
                cases.append((m,edges,t,4))
    cases += [(4,[],0,4),(4,[(0,1,1),(0,2,0),(0,3,0)],1,4),
              (2,[(0,1,1)],1,6),(4,[(0,1,1),(2,3,0)],1,4)]
    for m,edges,t,k in cases:
        want = sum(sum(edges[i][2] for i in F)==t
                   for F in matchings(m,[(u,v) for u,v,z in edges]))
        total += check(*weighted(m,edges,t,k),m,k,want)
    print(len(cases),"reductions passed,",total,"skeleton matchings")
    print("square example:",check(*squares(3,3),3,3,1,True),"matchings")
