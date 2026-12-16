"""jetorder.md. Python >=3.10 with NetworkX, assertions enabled.
Compare compressed signed polynomials with sparse elimination on
the actual split graphs. Requires NetworkX and SciPy. This is a finite regression check.
"""
from heapq import heapify, heappop, heappush
from random import Random
import networkx as nx
from detbasis import det
from rootsafe import coprime, transform
from starweb import P, independent


def sparse(G,left,z):
    """Signed determinant by sparse elimination, including permutation sign."""
    L = sorted(left & set(G))
    R = sorted(set(G)-left)
    if len(L)!=len(R):
        return 0
    col = {v:i for i,v in enumerate(R)}
    rows = [{col[v]:G[i][v]['gain']*pow(z,G[i][v]['red'],P)%P
             for v in G[i]} for i in L]
    hits = [set() for j in R]
    for i,row in enumerate(rows):
        for j in row:
            hits[j].add(i)
    Q = [(len(row),i) for i,row in enumerate(rows)]
    heapify(Q)
    sign = x = y = 0
    ans = 1
    while Q:
        k,i = heappop(Q)
        if rows[i] is None or len(rows[i])!=k:
            continue
        if not k:
            return 0
        row = rows[i]
        j = min(row,key=lambda j:(len(hits[j]),j))
        sign += (x>>i).bit_count()+(y>>j).bit_count()
        x |= 1<<i
        y |= 1<<j
        ans = ans*row[j]%P
        inv = pow(row[j],-1,P)
        for t in row:
            hits[t].remove(i)
        rows[i] = None
        for u in list(hits[j]):
            a = rows[u][j]*inv%P
            for t,c in row.items():
                val = (rows[u].get(t,0)-a*c)%P
                if val:
                    rows[u][t] = val
                    hits[t].add(u)
                else:
                    rows[u].pop(t,None)
                    hits[t].discard(u)
            heappush(Q,(len(rows[u]),u))
    return (-ans if sign%2 else ans)%P


def interpolate(vals):
    return [sum(a*b for a,b in zip(row,vals))%P
            for row in transform(len(vals)-1)]


def evaluate(f,z):
    x = 0
    for c in reversed(f):
        x = (x*z+c)%P
    return x


class Board:
    def __init__(self,m,r):
        self.m,self.r = m,r
        self.s,self.a,self.L = 4*r+6,2*r+2,m+1
        self.n = n = m+self.s
        self.d = n-1+self.s*self.L
        rng = Random(1201+m)
        def gain():
            return rng.randrange(1,P)
        self.jump = {(i,(i+k)%n):gain() for i in range(n)
                     for k in range(1,self.s+1)}
        self.light = [[gain() for _ in range(self.a)] for _ in range(m)]
        self.medium = [[gain() for _ in range(self.a-1)] for _ in range(m)]
        for B in self.medium:
            B.append(-sum(B)%P)
            assert B[-1]
        self.drift = [gain() for _ in range(m)]
        self.slot = [gain() for _ in range(self.s)]
        self.xt,self.yt,self.yb,self.yc = [gain() for _ in range(4)]

    def value(self,z,u=0,drop=None,outer=False):
        n,m,d = self.n,self.m,self.d
        M = [[0]*(n+int(outer)) for _ in range(n+int(outer))]
        for (i,j),g in self.jump.items():
            M[i][j] = g*z%P
        for i in range(m):
            M[i][i] = (-sum(self.light[i])-u*z*self.drift[i])%P
        for i,g in enumerate(self.slot,m):
            M[i][i] = (-1)**self.L*g*pow(z,-self.L,P)%P
        if outer:
            M[0][n] = self.xt
            M[n][n] = self.yt*pow(z,2*d,P)%P
            for i,g in enumerate((self.yb,self.yc)):
                M[n][i] = (-1)**(3*d)*g*pow(z,3*d,P)%P
        if drop is not None:
            M = [row[:drop]+row[drop+1:] for row in M[1:]]
        return det(M)*pow(z,self.s*self.L,P)%P

    def build(self,u):
        n,m,d = self.n,self.m,self.d
        G = nx.Graph()
        t,y = 2*n,2*n+1
        G.add_nodes_from(range(y+1))
        def path(i,j,bits,g):
            seq = [i]+list(range(len(G),len(G)+len(bits)-1))+[j]
            for k,c in enumerate(bits):
                G.add_edge(seq[k],seq[k+1],red=c,gain=g if not k else 1)
            return seq
        path(0,t,[0],self.xt)
        T = path(t,y,[1,0]*(2*d)+[0],self.yt)
        B = path(n,y,[1,0]*(3*d)+[0],self.yb)
        C = path(n+1,y,[1,0]*(3*d)+[0],self.yc)
        for j in range(self.a):
            if j==1:
                for (i,k),g in self.jump.items():
                    path(i,k+n,[1],g)
            for i in range(m):
                path(i,i+n,[0,0,0],self.light[i][j])
                g = (self.medium[i][j]+(u*self.drift[i] if not j else 0))%P
                assert g
                path(i,i+n,[1,0,0],g)
        for i,g in enumerate(self.slot,m):
            path(i,i+n,[0,1]*self.L+[0],g)
        # Neighbor insertion order places jumps between the designated pairs.
        H,port,rep,sign = nx.Graph(),{},{},{}
        for i in G:
            h = G.degree(i)
            seq = list(range(len(H),len(H)+(1 if i==y else 2*h-1)))
            nx.add_path(H,seq,red=0,gain=1)
            rep[i] = seq[0]
            for j,v in enumerate(G[i]):
                port[i,v] = seq[0 if i==y else 2*j]
                # Bipartite cofactor sign of the chosen port in its shore.
                sign[i,v] = 1 if i==y else (-1)**j
        for i,j,data in G.edges(data=True):
            H.add_edge(port[i,j],port[j,i],red=data['red'],
                       gain=data['gain']*sign[i,j]*sign[j,i]%P)
        assert nx.is_connected(H) and max(dict(H.degree()).values())==3
        colors = nx.bipartite.color(H)
        left = {i for i in H if colors[i]==colors[rep[y]]}
        red = [e for e in H.edges if H.edges[e]['red']]
        ends = {i for e in red for i in e}
        assert len(ends)==2*len(red) and H.subgraph(ends).size()==len(red)
        return H,left,rep[y],[rep[v] for v in [B[0],C[0],T[2*(2*d-m)]]],(port[0,t],port[t,0])


def residual_tests(H,left,y,names,xt):
    """Damage actual split graph. Factor via alternating SCCs and
    interpolate the positive-width determinants at the given gains.
    """
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import min_weight_full_bipartite_matching
    def extremes(J):
        L = sorted(set(J)&left)
        C = {j:k for k,j in enumerate(sorted(set(J)-left))}
        result = []
        for sign in (1,-1):
            a,b,w = zip(*[(i,C[v],2+sign*J[u][v]['red'])
                          for i,u in enumerate(L) for v in J[u]])
            M = csr_matrix((w,(a,b)),shape=(len(L),len(L)))
            I,K = min_weight_full_bipartite_matching(M)
            result.append(sign*(int(M[I,K].sum())-2*len(L)))
        return result
    # One edit at xt forces the long paths, plus one at a board port.
    # Also test deletion pairs on the full graph, including nonports.
    v = names[0]
    probes = [([y,u],[]) for u in names+[v+2,v+10]]
    probes += [([],[xt,e]) for e in list(H.edges(range(v+2,v+22)))[::4]]
    polys = {}
    for removed,cut in probes:
        J = H.copy()
        J.remove_nodes_from(removed)
        J.remove_edges_from(cut)
        L = left & set(J)
        match = nx.bipartite.maximum_matching(J,top_nodes=L)
        if len(match)<len(J):
            continue
        D = nx.DiGraph((i,match[j]) for i in L for j in J[i])
        for S in nx.strongly_connected_components(D):
            if len(S)==1:
                continue
            K = J.subgraph(S | {match[v] for v in S}).copy()
            key = frozenset(K.edges)
            if key in polys:
                continue
            lo,hi = extremes(K)
            F = interpolate([sparse(K,left,z)*pow(z,-lo,P)%P
                             for z in range(1,hi-lo+2)])
            assert F[0] and F[-1] and sum(F)%P
            assert coprime(F,[i*F[i]%P for i in range(1,len(F))])
            assert all(coprime(F,Q) for Q in polys.values())
            polys[key] = F
    assert len(polys)>=4
    print('distinct residual factor widths',sorted(len(f)-1 for f in polys.values()))


def check(m,r,physical):
    A = Board(m,r)
    d = A.d
    f,g = [interpolate([A.value(z,drop=i) for z in range(1,d+2)])
           for i in range(2)]
    assert f[0] and f[-1] and g[-1] and coprime(f,g)
    for F in [f,g]:
        F = F[next(i for i,c in enumerate(F) if c):]
        assert coprime(F,[i*F[i]%P for i in range(1,len(F))])
    # Check the Sylvester block by actual elimination too.
    if physical:
        rows = [[0]*j+F+[0]*(d-j-1) for F in (f,g) for j in range(d)]
        assert len(independent(rows))==2*d
    samples = [interpolate([A.value(z,u) for z in range(1,d+3)])
               for u in range(m+1)]
    for k in range(m+1):
        # Check that the sequence equals a nonzero multiple of u^k.
        # Its degree is at most m by multilinearity in the changed links.
        assert samples[1][k]
        assert all(fu[k]==samples[1][k]*pow(u,k,P)%P
                   for u,fu in enumerate(samples))
    print('m, edit budget, basis size, orders',m,r,4*d+1,list(range(1,m+1)))
    if not physical:
        return
    for u in (0,1):
        H,left,y,names,xt = A.build(u)
        for j,v in enumerate([None]+names):
            J = H.copy()
            if v is not None:
                J.remove_nodes_from([y,v])
            ratios = []
            for z in (1,2,13):
                p = A.value(z,u,outer=True) if not j else (
                    A.value(z,u,drop=j-1) if j<=2 else
                    evaluate(samples[u],z)*pow(z,2*d-m,P)%P)
                ratios.append(sparse(J,left,z)*pow(p,-1,P)%P)
            assert ratios[0] and len(set(ratios))==1
        if not u:
            # Independently check signed survival at one against graph
            # matching on samples damaged at arbitrary physical vertices.
            if m==2:
                residual_tests(H,left,y,names,xt)
            rng = Random(m)
            E = sorted(H.edges)
            ok = 0
            for i in range(12):
                J = H.copy()
                if i%3==0:
                    J.remove_edges_from(rng.sample(E,2))
                elif i%3==1:
                    J.remove_nodes_from(rng.choice(E))
                else:
                    J.remove_nodes_from([rng.choice(sorted(left)),
                                         rng.choice(sorted(set(H)-left))])
                match = nx.bipartite.maximum_matching(J,top_nodes=left & set(J))
                assert bool(sparse(J,left,1))==(len(match)==len(J))
                ok += len(match)==len(J)
            print('split vertices, matchable samples out of 12',len(H),ok)


if __name__=='__main__':
    import sys
    # Hopcroft-Karp recurses along the long alternating paths in this test.
    sys.setrecursionlimit(max(sys.getrecursionlimit(),10000))
    check(2,2,True)
    check(4,2,True)
    check(7,3,False)
