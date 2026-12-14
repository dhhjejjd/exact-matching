"""Affine filtering for Exact Matching. Pair i = {2i,2i+1}.
Input sorted endpoints -> red bit, including a reference perfect matching.
Python 3.10+. Returns support, no multiplicities.
"""
from functools import lru_cache
from random import Random


def basis(rows):
    piv = {}
    for x in rows:
        while x:
            j = x.bit_length()
            if j not in piv:
                piv[j] = x
                break
            x ^= piv[j]
    return tuple(piv[j] for j in sorted(piv,reverse=True))


def contains(A,x):
    for v in A:
        x = min(x,x^v)
    return x==0


def meet(A,B):
    # Dependencies between two independent lists give an intersection basis.
    piv = {}
    out = []
    for x in A+B:
        y = x if len(piv)<len(A) else 0
        while x:
            j = x.bit_length()
            if j not in piv:
                piv[j] = (x,y)
                break
            v,w = piv[j]
            x,y = x^v,y^w
        if not x:
            out.append(y)
    return basis(out)


def scan(graph,n,refine=True):
    # graph in topological order; label is a tail mask or zero.
    top = 1<<n
    goal = 2*top-1
    def shift(A,b):
        return tuple(x^b if x&top else x for x in A)
    N = len(graph)
    R = [[] for _ in graph]
    for i,edges in enumerate(graph):
        for j,b,r in edges:
            assert i<j
            R[j].append((i,b,r))
    def combine(edges):
        return basis(x for j,b,_ in edges for x in shift(H[j],b))
    H = [(top,)]
    for i in range(1,N):
        H.append(combine(R[i]))
    def shrink(i,A):
        K = meet(H[i],A)
        if not K or not K[0]&top:
            K = ()
        changed = len(K)<len(H[i])
        H[i] = K
        return changed
    shrink(N-1,(goal,))
    for i in reversed(range(N-1)):
        shrink(i,combine(graph[i]))
    initial = max(0,max(map(len,H))-1)
    if refine:
        while True:
            changed = False
            for i in range(1,N):
                changed |= shrink(i,combine(R[i]))
            for i in reversed(range(N-1)):
                changed |= shrink(i,combine(graph[i]))
            if not changed:
                break
    width = max(0,max(map(len,H))-1)
    dp = [dict() for _ in graph]
    if H[0]:
        dp[0][top] = 1
    for i,edges in enumerate(graph):
        for j,b,r in edges:
            for x,counts in dp[i].items():
                y = x^b
                if not x&b and contains(H[j],y):
                    dp[j][y] = dp[j].get(y,0) | (counts<<r)
    return dp[-1].get(goal,0),width,initial


def solve(n,E,odd=True,refine=True):
    ref = [E[2*i,2*i+1] for i in range(n)]
    arcs = [[] for _ in range(2*n)]
    for (a,b),r in E.items():
        arcs[a].append((b^1,r))
        arcs[b].append((a^1,r))
    # state: number of arcs consumed, first odd phase flag,
    # current root pair, current state (-1 between cycles), parity.
    start = (0,int(odd),-1,-1,0)
    end = (n,0,n,-1,0)
    def edges(key):
        t,f,s,v,p = key
        if v<0:
            if t<n:
                for i in range(s+1,n):
                    yield (t,f,i,2*i,0),0,0
            return
        a = v//2
        for u,r in arcs[v]:
            b = u//2
            q = p^r^ref[a] if f else 0
            if u==2*s:
                if f and q!=1:
                    continue
                nxt = end if t+1==n else (t+1,0,-1 if f else s,-1,0)
            elif t+1<n and b!=s and a!=b and (f or b>s):
                nxt = (t+1,f,s,u,q)
            else:
                continue
            yield nxt,1<<a,r
    order = [start]
    seen = {start,end}
    for key in order:
        for nxt,_,_ in edges(key):
            if nxt not in seen:
                order.append(nxt)
                seen.add(nxt)
    order.sort(key=lambda x:(x[0],x[3]>=0))
    order.append(end)
    index = {v:i for i,v in enumerate(order)}
    graph = [[(index[y],b,r) for y,b,r in edges(v)] for v in order]
    mask,w,w0 = scan(graph,n,refine)
    return {k for k in range(n+1) if mask>>k&1 and
            (not odd or (k-sum(ref))%2)},w,w0


def direct(n,E):
    @lru_cache(None)
    def dp(S):
        if not S:
            return {0}
        j = S.bit_length()-1
        return {r+E[i,j] for i in range(j) if S>>i&1 and (i,j) in E
                for r in dp(S^(1<<j)^(1<<i))}
    return dp((1<<(2*n))-1)


def gates(m):
    n = 2*m+2
    E = {(i,i+1):0 for i in range(0,2*n,2)}
    for i in range(2*m):
        E[tuple(sorted((2*i,2*((i+1)%(2*m))+1)))] = int(i==2)
    for d,i in enumerate((0,m)):
        for a in (0,1):
            E[2*i+a,2*i+2+a] = int(i==0)
        x = 2*(2*m+d)
        E[2*i+4,x+1] = int(i==0)
        E[2*i+7,x] = 0
    return n,E


if __name__=='__main__':
    rng = Random(251)
    tests = 0
    drops = 0
    for n in range(2,9):
        for _ in range(35):
            E = {(i,j):rng.randrange(2) for j in range(2*n) for i in range(j)
                 if i//2==j//2 or rng.random()<.29}
            expected = direct(n,E)
            ref = sum(E[i,i+1] for i in range(0,2*n,2))
            for odd in (False,True):
                out,w,w0 = solve(n,E,odd)
                assert out=={k for k in expected if not odd or (k-ref)%2}
                assert w<=w0
                tests += 1
                drops += w<w0
    print('spectra, strict drops after first sweep:',tests,drops)
    for m in (5,8,12,18):
        n,E = gates(m)
        for dense in (False,True):
            if dense:
                for a in (0,m):
                    for i in range(a+2,a+m):
                        for j in range(a+2,i-1):
                            E[2*j+1,2*i] = int(j==2)
            out,w,w0 = solve(n,E)
            print('two gates',n,dense,out,w,w0)
            assert out=={1} and w<=w0<=8
    for n in (5,7,10):
        E = {(i,j):int((i,j)==(0,3)) for j in range(2*n) for i in range(j)}
        out,w,w0 = solve(n,E)
        print('clique',n,out,w,w0)
        assert out=={1} and w>=n-4

