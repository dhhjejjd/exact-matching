"""Checks for laps.md. Python 3.10+, NetworkX."""
from itertools import product
from random import Random
from math import ceil
import networkx as nx


def instance(k,m,g):
    assert k>=1 and m>=2*k+3
    t = 4*k+2
    sites = g*(m-1)+1
    G = nx.Graph()
    paths = {}
    def edge(u,v,c):
        u,v = (0,*u),(1,*v)
        if c==2:
            x,y = (1,-1,len(paths)),(0,-1,len(paths))
            seq = [u,x,y,v]
        else:
            seq = [u,v]
        path = []
        for i,(s,h) in enumerate(zip(seq,seq[1:])):
            e = tuple(sorted((s,h)))
            G.add_edge(*e,cost=int(c>0 and i!=1))
            path.append(e)
        paths[u,v] = path

    for s,i,j in product(range(sites),range(t),range(t)):
        edge((s,i),(s,j),0)
    rings = []
    for r in range(g):
        start = 1+r*(m-1)
        cycle = [0]+list(range(start,start+m-1))+[0]
        rings.append(list(zip(cycle,cycle[1:])))
        for j,(s,h) in enumerate(rings[-1]):
            for i in range(t):
                edge((s,i),(h,i),int(j<2*k+1))
                edge((h,i),(s,i),1 if j<2*k+1 else 2)

    def encode(cross):
        chosen = {((0,s,i),(1,h,i)) for s,h,i in cross}
        rows,cols = [set(e[a] for e in chosen) for a in (0,1)]
        for s in range(sites):
            R = [i for i in range(t) if (0,s,i) not in rows]
            C = [i for i in range(t) if (1,s,i) not in cols]
            assert len(R)==len(C)
            chosen.update(((0,s,i),(1,s,j)) for i,j in zip(R,C))
        M = {e for key,p in paths.items() for e in (p[::2] if key in chosen else p[1::2])}
        assert nx.is_perfect_matching(G,M)
        return M

    def cost(M):
        return sum(G[u][v]['cost'] for u,v in M)

    for ring in rings:
        lap = encode([(s,h,0) for s,h in ring])
        assert cost(lap)==2*k+1
        def batch(part):
            return encode([(s,h,0) for s,h in part]+[(h,s,1) for s,h in part])
        sets = []
        for a in range(0,m,k+1):
            part = ring[a:a+k+1]
            M = batch(part[:1])
            for j in range(1,len(part)):
                U = M | batch(part[j:j+1])
                M = batch(part[:j+1])
                assert M<=U
            assert cost(M)==2*len(part)
            sets.append(M)
        assert len(sets)==ceil(m/(k+1))
        assert lap<=set.union(*sets)
        for i in range(len(sets)):
            assert not lap<=set.union(*(sets[:i]+sets[i+1:]))
    return G,paths,rings,t


def check_affine(G,paths,rings,t):
    # Explicit zero and one-pair matching differences in original coordinates.
    # Reduction modulo a prime gives a lower bound on rational rank.
    pivots = {}
    p = 1000003
    def insert(cells):
        v = {}
        for s,i,h,j,a in cells:
            e = ((0,s,i),(1,h,j))
            assert e in paths
            v[e] = a%p
        while v:
            e = min(v)
            if e not in pivots:
                inv = pow(v[e],-1,p)
                pivots[e] = {k:x*inv%p for k,x in v.items()}
                return
            a = v[e]
            for k,x in pivots[e].items():
                v[k] = (v.get(k,0)-a*x)%p
                if not v[k]:
                    del v[k]
    for s in {u[1] for u,v in paths}:
        for i,j in product(range(1,t),repeat=2):
            insert([(s,0,s,0,1),(s,i,s,j,1),(s,0,s,j,-1),(s,i,s,0,-1)])
    for ring in rings:
        for s,h in ring:
            for i,j in product(range(t),repeat=2):
                insert([(s,i,h,i,1),(h,j,s,j,1),(s,i,s,j,-1),(h,j,h,i,-1)])
    assert len(pivots)==G.number_of_edges()-len(G)+1-len(rings)
    for ring in rings:
        insert([(s,0,h,0,1) for s,h in ring]+[(s,0,s,0,-1) for s,h in ring])
    assert len(pivots)==G.number_of_edges()-len(G)+1


def queries(G,k):
    rng = Random(774)
    for _ in range(24):
        H = G.copy()
        forced = 0
        for a,b in rng.sample(list(G.edges()),k):
            if not H.has_edge(a,b):
                continue
            if rng.randrange(2):
                forced += H[a][b]['cost']
                H.remove_nodes_from([a,b])
            else:
                H.remove_edge(a,b)
        M = nx.min_weight_matching(H,weight='cost')
        if 2*len(M)==len(H):
            value = forced+sum(G[a][b]['cost'] for a,b in M)
            assert value<=2*k and value%2==0


def flows(k,m):
    # A boundary carrying p opposite pairs allows a net flow z.
    spectrum = {}
    for z in range(-2*k-2,2*k+3):
        base = sum(max(z,0)*int(j<2*k+1)+max(-z,0)*(1 if j<2*k+1 else 2)
                   for j in range(m))
        for p in range(k+2):
            if base+2*p<=2*k+2:
                spectrum.setdefault(base+2*p,set()).add(z)
    assert spectrum=={**{2*j:{0} for j in range(k+2)},2*k+1:{1}}


if __name__=='__main__':
    for k,m,g in [(1,5,1),(2,9,2),(3,17,3),(4,26,1)]:
        flows(k,m)
        G,P,R,t = instance(k,m,g)
        check_affine(G,P,R,t)
        if k<=2:
            queries(G,k)
        print('k, length, rings, threshold:',k,m,g,ceil(m/(k+1)))
