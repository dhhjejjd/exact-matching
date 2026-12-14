"""Finite checks of directed.md. Python 3 with NetworkX 3.x."""
from itertools import combinations_with_replacement
from random import Random
import networkx as nx


class Grid:
    def __init__(self,k,n=None):
        self.k = k
        self.n = n = n or 20*k+5
        self.paths = {}
        self.tag = {}
        self.blue = nx.DiGraph()
        self.A = {}
        self.core = nx.DiGraph()
        def center(x,tag):
            leaf = ('leaf',x)
            self.A[x],self.A[leaf] = leaf,x
            self.tag[x],self.tag[leaf] = tag,None
            self.blue.add_edge(x,leaf)
            self.blue.add_edge(leaf,x)
        def path(x,y,length,tag):
            self.core.add_edge(x,y,loss=length)
            P = [x]
            for r in range(1,length):
                v = ('aux',x,y,r)
                if r%2:
                    self.A[v] = v
                    self.tag[v] = tag
                else:
                    center(v,tag)
                P.append(v)
            P.append(y)
            nx.add_path(self.blue,P)
            self.paths[x,y] = P
        for j in range(n+1):
            for h in range(k+2):
                center((j,h),('block',j,h) if h else ('step',j))
        for j in range(n+1):
            for h in range(k+1):
                u,v = (j,h),(j,h+1)
                path(u,v,2,('block',j,None))
                path(v,u,2,('block',j,None))
            if j<n:
                path((j,0),(j+1,0),2,('step',j))
            if j:
                for h in range(1,k+2):
                    path((j,h),(j-1,h),6,('block',j,h))
        path((n,0),(0,0),1,None)
        self.tag[n,0] = None
        for i in range(1,2*k+2):
            path((i,0),(n-i,0),1,None)
        self.Y = self.expand([[(i,0) for i in range(n+1)]])
        assert set(self.A)==set(self.blue)==set(self.A.values())
        assert all(i==j or self.blue.has_edge(i,j) for i,j in self.A.items())
        assert len(self.Y)==2*n+1

    def expand(self,cycles):
        # Store the nonidentity part only. All other rows take identities.
        M = {}
        for C in cycles:
            for x,y in zip(C,C[1:]+C[:1]):
                P = self.paths[x,y]
                for u,v in zip(P,P[1:]):
                    assert u not in M and self.blue.has_edge(u,v)
                    M[u] = v
        assert set(M)==set(M.values())
        return M

    def evade(self,rows):
        k,n = self.k,self.n
        assert len(rows)<=k
        marked,blocks = set(),[]
        for v in rows:
            tag = self.tag[v]
            if tag is None:
                continue
            if tag[0]=='step':
                marked.add(tag[1])
            else:
                _,j,h = tag
                blocks.append((j,h))
                marked.update({j-1,j}&set(range(n)))
        i = next(a for a in range(1,2*k+2) if {a,n-a-1}.isdisjoint(marked))
        cycles = [[(j,0) for j in [*range(i+1),*range(n-i,n+1)]]]
        j = i+1
        while j<n-i-1:
            if j not in marked:
                j += 1
                continue
            a = j
            while j in marked:
                j += 1
            b = j
            blocked = {h for x,h in blocks if a<=x<=b}
            d = next(r for r in range(1,k+2) if r not in blocked)
            cycles.append([(x,0) for x in range(a,b+1)] +
                          [(b,h) for h in range(1,d+1)] +
                          [(x,d) for x in range(b-1,a-1,-1)] +
                          [(a,h) for h in range(d-1,0,-1)])
        M = self.expand(cycles)
        assert len(M)<=36*k+6 and len(M)<len(self.Y)
        assert all(M.get(x,x)==self.Y.get(x,x) for x in rows)

    def check_odd(self):
        # A shortest odd closed walk uses a unit arc. Compute the shortest
        # even return from its head to its tail in the parity double cover.
        G = nx.DiGraph()
        for u,v,L in self.core.edges(data='loss'):
            for r in (0,1):
                G.add_edge((u,r),(v,(r+L)%2),weight=L)
        gaps = [1+nx.shortest_path_length(G,(v,0),(u,0),weight='weight')
                for u,v,L in self.core.edges(data='loss') if L==1]
        assert min(gaps)==len(self.Y) and gaps.count(len(self.Y))==1

    def check_flips(self):
        # Explicit assignment transitions. Only used for miniature layouts.
        D = nx.DiGraph()
        for x in self.blue:
            for y in [x,*self.blue[x]]:
                if self.A[x]!=y:
                    D.add_edge(x,self.A[y],gain=int(x==y)-int(x==self.A[x]))
        gains = [sum(D[u][v]['gain'] for u,v in zip(C,C[1:]+C[:1]))
                 for C in nx.simple_cycles(D)]
        assert min(gains)>=0 and max(gains)==2
        print('miniature',self.n,'columns minus one, flips',len(gains))


if __name__=='__main__':
    for k,n in [(0,5),(1,9)]:
        Grid(k,n).check_flips()
    rng = Random(203)
    for k in (1,2,4,10,20):
        G = Grid(k)
        G.check_odd()
        labels = list(G.A)
        count = 0
        if k==1:
            for x in labels:
                G.evade([x])
                count += 1
        if k==2:
            reps = list({t:v for v,t in G.tag.items()}.values())
            for rows in combinations_with_replacement(reps,2):
                G.evade(rows)
                count += 1
        for _ in range(200):
            s = rng.randrange(k+1)
            G.evade(rng.sample(list(G.Y),s)+rng.sample(labels,k-s))
            count += 1
        print('k',k,'labels',len(labels),'odd loss',len(G.Y),'checks',count)
