"""Blind inversion tests for pinhalf. Python 3.10+, NetworkX. Run without -O."""
from array import array
from itertools import combinations
from math import gcd
import networkx as nx
from pinhalf import core, params, edges


def decode(N, stream):
    # Promised image. No source labels, target, size parameters or tree data.
    par = array('i', [-1])*N
    left, right = array('i'), array('i')
    for x,y,a,b in stream:
        if a:
            par[x] = y
        if b:
            par[y] = x
        if not (a or b):
            left.append(x)
            right.append(y)
    roots = [x for x in range(N) if par[par[x]]==x]
    owner = array('i', [-1])*N
    depth = array('i', [0])*N
    degree = bytearray(N)
    for i,x in enumerate(roots):
        owner[x], depth[x] = i,1
    height = [1]*len(roots)
    for x in range(N):
        if depth[x]:
            continue
        path = []
        while not depth[x]:
            path.append(x)
            degree[par[x]] += 1
            x = par[x]
        i = owner[x]
        for y in reversed(path):
            owner[y], depth[y] = i, depth[x]+1
            x = y
        height[i] = max(height[i],depth[x])
    W = max(height)
    small = [i for i,h in enumerate(height) if h<W]
    n = len(small)
    r,b = n//2,(len(roots)-n)//2
    P = 8*n*n
    delta = 4*P+1
    assert W==64*b*P and n==2*r
    base = [0]*len(roots)
    for x,d in enumerate(degree):
        if d==2:
            i = owner[x]
            base[i] = max(base[i],depth[x]+1)
    # Twice the potentials, ordinary budgets
    A = [2*h if h else delta for h in base]
    C = [h or delta for h in base]
    assert sum(C)+r<W//2 and r+b<W//2
    k = N//2-b*W-sum(base)-b*delta
    assert 0<=k<=r
    G = nx.Graph()
    G.add_nodes_from(small)
    taken = set()
    def test(i,j,w):
        z = 2*w-A[i]-A[j]
        q = -((2-z)//W)
        d = z-W*q
        assert -2*(C[i]+C[j])<=d<=2
        if d<2*(1-r-b):
            return
        if base[i] and base[j]:
            assert q==0 and d in (0,2) and not G.has_edge(i,j)
            G.add_edge(i,j,red=d//2)
        else:
            assert not base[i] and not base[j] and q==2 and d==0
            assert i not in taken and j not in taken
            taken.update([i,j])
    for x,y in zip(left,right):
        test(owner[x],owner[y],depth[x]+depth[y])
    for i,x in enumerate(roots):
        if x<par[x]:
            test(i,owner[par[x]],0)
    assert len(taken)==2*b
    return G,k


def spectrum(G):
    # Independent brute force over edge subsets, including empty spectra.
    out = [0]*(len(G)//2+1)
    for E in combinations(G.edges,len(G)//2):
        if len({x for e in E for x in e})==len(G):
            out[sum(G[u][v]['red'] for u,v in E)] += 1
    return out


def trial(n,t,k,E):
    b,p,W,delta = params(n,t)
    H,f,_,_,opens = core(n,E,k,b,delta)
    N = len(H)+2*b*W
    a = 7919
    while gcd(a,N)!=1:
        a += 2
    def label(x):
        return (a*x+123457)%N
    stream = ((label(y),label(x),v,u)
              for x,y,u,v in edges(H,f,n,b,p,W,opens))
    G,j = decode(N,stream)
    original = nx.Graph()
    original.add_nodes_from(range(n))
    for (x,y),c in E.items():
        original.add_edge(x,y,red=c)
    assert k==j and nx.is_isomorphic(G,original,edge_match=lambda x,y:x==y)
    assert spectrum(original)==spectrum(G)
    print(N,j,spectrum(G),flush=True)


if __name__=='__main__':
    trial(4,0,0,{})
    trial(4,1,1,{(0,1):1,(2,3):1,(0,3):0,(1,2):0})
    trial(6,2,3,{(i,j):int(i//2==j//2) for i,j in combinations(range(6),2)})

