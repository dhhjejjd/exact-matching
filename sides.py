"""Minimum cost with an exact blue count. Python 3.10+, NetworkX 3.x.
R: (u,v)->integer red cost, u<v. A[u]: type->assignment cost.
B: (i,j)->blue pair cost, i<=j. Types range from 0 to p-1.
Witness edges are (u,v,i,j), with both types -1 on red edges.
"""
from itertools import combinations_with_replacement, product
from random import Random
import networkx as nx


def pm(G):
    M = nx.min_weight_matching(G)
    return M if 2*len(M)==len(G) else None


def options(u,v,R,A,B):
    if (u,v) in R:
        yield R[u,v],-1,-1
    for i,a in A[u].items():
        for j,b in A[v].items():
            key = min(i,j),max(i,j)
            if key in B:
                yield a+b+B[key],i,j


def seed(R,A,B,p):
    n = len(A)
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for v in range(n):
        for u in range(v):
            best = min(options(u,v,R,A,B),default=None)
            if best:
                c,i,j = best
                G.add_edge(u,v,weight=c,types=(i,j))
    M = pm(G)
    if M is None:
        return None
    x = [0]*p
    for u,v in M:
        for i in G[u][v]['types']:
            if i>=0:
                x[i] += 1
    return tuple(x)


def fixed(R,A,B,x):
    n = len(A)
    T = [i for i,m in enumerate(x) for _ in range(m)]
    H = nx.Graph()
    H.add_nodes_from(range(len(T)))
    for v,j in enumerate(T):
        for u in range(v):
            if (T[u],j) in B:
                H.add_edge(u,v,weight=B[T[u],j])
    P = pm(H)
    if P is None:
        return None
    G = nx.Graph()
    G.add_nodes_from(range(n+len(T)))
    G.add_weighted_edges_from((u,v,c) for (u,v),c in R.items())
    for u,D in enumerate(A):
        for v,i in enumerate(T):
            if i in D:
                G.add_edge(u,n+v,weight=D[i])
    M = pm(G)
    if M is None:
        return None
    pos,W = {},[]
    for e in M:
        u,v = sorted(e)
        if v<n:
            W.append((u,v,-1,-1))
        else:
            pos[v-n] = u
    for i,j in P:
        W.append((pos[i],pos[j],T[i],T[j]))
    cost = sum(G[u][v]['weight'] for u,v in M)+sum(H[i][j]['weight'] for i,j in P)
    return cost,W


def solve(R,A,B,p,k):
    n = len(A)
    x = seed(R,A,B,p)
    if x is None:
        return None
    cap = [sum(i in D for D in A) for i in range(p)]
    def value(y):
        z = fixed(R,A,B,y)
        if z is not None:
            c,W = z
            return (abs(sum(y)//2-k),c),y,W
    cur = value(x)
    radius = 4*p
    while True:
        key,x,W = cur
        ranges = [range(max(0,a-radius),min(b,a+radius)+1) for a,b in zip(x,cap)]
        best = cur
        for y in product(*ranges):
            total = sum(y)
            if total>n or total%2 or y==x or abs(total//2-k)>best[0][0]:
                continue
            z = value(y)
            if z is not None and z[0]<best[0]:
                best = z
        if key[0] and best[0][0]==key[0]:
            return None
        if best is cur:
            return None if key[0] else (key[1],W)
        cur = best


def brute(R,A,B):
    ans = {}
    def rec(S,b,c):
        if not S:
            ans[b] = min(c,ans.get(b,c))
            return
        u = min(S)
        for v in S-{u}:
            for w,i,j in options(u,v,R,A,B):
                rec(S-{u,v},b+(i>=0),c+w)
    rec(set(range(len(A))),0,0)
    return ans


def verify(R,A,B,k,result):
    c,W = result
    assert sorted(x for edge in W for x in edge[:2])==list(range(len(A)))
    assert sum(i>=0 for u,v,i,j in W)==k
    assert c==sum(R[min(u,v),max(u,v)] if i<0 else
                  A[u][i]+A[v][j]+B[min(i,j),max(i,j)] for u,v,i,j in W)


if __name__=='__main__':
    rng = Random(831)
    tests = 0
    for n in (4,6,8):
        for _ in range(12):
            p = rng.randint(1,3)
            def cost():
                return rng.randint(-8,9)
            A = [{i:cost() for i in range(p) if rng.random()<.47} for u in range(n)]
            B = {e:cost() for e in combinations_with_replacement(range(p),2)
                 if rng.random()<.58}
            R = {(u,v):cost() for v in range(n) for u in range(v) if rng.random()<.45}
            ans = brute(R,A,B)
            for k in range(n//2+1):
                z = solve(R,A,B,p,k)
                assert (z is None)==(k not in ans)
                if z is not None:
                    verify(R,A,B,k,z)
                    assert z[0]==ans[k]
                tests += 1
    print('weighted comparisons',tests)
    # At least ten moves needed from the all-red minimum.
    n = 40
    R = {(i,i+1):-1 for i in range(0,n,2)}
    A = [{0:0} for _ in range(n)]
    B = {(0,0):0}
    z = solve(R,A,B,1,20)
    verify(R,A,B,20,z)
    assert z[0]==0
    # The only profiles of the two rings at the intermediate target.
    for a in range(2,31):
        b = a+1
        assert [(i,j) for i in range(b+1) for j in range(a+1)
                if a*i+b*j==a*b]==[(0,a),(b,0)]
    print('multi-step and two-ring checks passed')

