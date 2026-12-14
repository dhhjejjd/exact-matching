"""Rooted long-cycle DP, Python 3.10+. Inputs: (i,j)->red bit, diagonal present.
Small-instance checker exercises local DP even when ordinary subset DP is cheaper.
"""
from collections import defaultdict,Counter
from functools import lru_cache
from random import Random


def sign(a,b):
    return (-1)**sum((a>>(i+1)).bit_count() for i in range(b.bit_length()) if b>>i&1)


def solve(n,E,ref=None):
    if ref is None:
        ref = [E[i,i] for i in range(n)]
    adj = [[j for j in range(n) if (i,j) in E] for i in range(n)]
    def bit(i,j):
        return E[i,j]^ref[i]
    def bfs(i):
        Q = [(i,0)]
        D = {(i,0):0}
        for v,p in Q:
            for j in adj[v]:
                y = j,p^bit(v,j)
                if y not in D:
                    D[y] = D[v,p]+1
                    Q.append(y)
        return D
    V = range(n)
    ds = [bfs(i) for i in V]
    g = min(ds[i].get((i,1),n+1) for i in V)
    if g>n:
        return {}
    L = n-g
    if g<=2*L:
        states = {(0,0)}
        for i in V:
            states = {(S|(1<<j),r+E[i,j]) for S,r in states for j in adj[i] if not S>>j&1}
        return {r:1 for S,r in states if (r-sum(ref))%2}
    dist = [[min(ds[i].get((j,p),n+1) for p in (0,1)) for j in V] for i in V]
    ball = [sum(1<<j for j in V if dist[i][j]+dist[j][i]<=2*L) for i in V]
    one = {(0,0,0):1}
    def add(A,B):
        for k,v in B.items():
            A[k] = A.get(k,0)+v
    def mul(A,B):
        D = defaultdict(int)
        for (a,b,r),x in A.items():
            for (c,d,t),y in B.items():
                if not (a&c or b&d):
                    D[a|c,b|d,r+t] += x*y*sign(a,c)*sign(b,d)
        return {k:v for k,v in D.items() if v}
    def edge(i,j):
        return {(1<<a,1<<b,E[i,j]):(i+1)**(a+b) for a in range(L) for b in range(L)}
    @lru_cache(None)
    def factor(excluded,through):
        # All short cycles avoiding excluded; if through>=0, only those
        # through this vertex, with negative sign for the inverse.
        sums = defaultdict(dict)
        for i in ([through] if through>=0 else V):
            if excluded>>i&1:
                continue
            walk = {i:one}
            for j in range(1,L+1):
                nxt = defaultdict(dict)
                for v,A in walk.items():
                    for u in adj[v]:
                        if excluded>>u&1 or (through<0 and u<i):
                            continue
                        add(nxt[u],mul(A,edge(v,u)))
                add(sums[j],nxt.get(i,{}))
                walk = nxt
        # exp of the signed sum, via the homogeneous recurrence.
        out = dict(one)
        coeff = [one]
        for j in range(1,L+1):
            Z = {}
            for t in range(1,j+1):
                add(Z,{k:(-t if through>=0 else t)*v
                       for k,v in mul(sums[t],coeff[j-t]).items()})
            assert all(v%j==0 for v in Z.values())
            coeff.append({k:v//j for k,v in Z.items() if v})
            add(out,coeff[-1])
        return out
    ans = Counter()
    for s in V:
        B = ball[s]
        states = {(s,0,1<<s,1<<s,0):factor(1<<s,-1)}
        for length in range(1,n+1):
            nxt = defaultdict(dict)
            for (v,p,U,H,r),A in states.items():
                for j in adj[v]:
                    b = 1<<j
                    t,q = r+E[v,j],p^bit(v,j)
                    if j==s:
                        if q and length>=g:
                            mask = (1<<(n-length))-1
                            for (a,c,y),z in A.items():
                                if a==c==mask:
                                    ans[t+y] += z
                        continue
                    if j<s or b&(U|H):
                        continue
                    Y = mul(A,factor(H|U,j))
                    add(nxt[j,q,(U&ball[j])|b,H|(b&B),t],Y)
            states = nxt
            if not states:
                break
    return {k:v for k,v in ans.items() if v}


def witness(n,E,k):
    ref = [E[i,i] for i in range(n)]
    assert (sum(ref)-k)%2
    if k not in solve(n,E,ref):
        return None
    G = dict(E)
    for edge in E:
        cost = G.pop(edge)
        if k not in solve(n,G,ref):
            G[edge] = cost
    return sorted(G)


def brute(n,E):
    ref = sum(E[i,i] for i in range(n))
    ans = Counter()
    def search(prefix):
        if len(prefix)==n:
            yield prefix
        else:
            for j in range(n):
                if j not in prefix and (len(prefix),j) in E:
                    yield from search(prefix+[j])
    for p in search([]):
        k = sum(E[i,v] for i,v in enumerate(p))
        if (k-ref)%2:
            S = set()
            for i in range(n):
                if i in S:
                    continue
                C = set()
                while i not in C:
                    C.add(i)
                    i = p[i]
                S |= C
                if sum(E[j,p[j]]-E[j,j] for j in C)%2:
                    break
            Y = sorted(set(range(n))-C)
            z = 1
            for i,v in enumerate(Y):
                for u in Y[:i]:
                    z *= (v-u)**2
            ans[k] += z
    return dict(ans)


if __name__=='__main__':
    rng = Random(97)
    checked = 0
    for g,L in [(4,0),(5,1),(5,2),(6,2),(10,3)]:
        for _ in range(5):
            n = g+L
            E = {(i,i):0 for i in range(n)}
            E.update({(i,(i+1)%g):int(i==g-1) for i in range(g)})
            for i in range(1,n):
                for j in range(1,n):
                    if (i,j) not in E and (g>i>j or (i>=g and j>=g)) and rng.random()<.32:
                        E[i,j] = 0
            if L>=2:
                E[g,g+1]=E[g+1,g]=0
                E[2,g]=E[g,2]=E[g,3]=0
                for i in range(2,g-1):
                    E[i+1,i]=0
            if L>=3:
                E[g+2,g+1]=E[g+1,g+2]=0
            E[g-1,1] = 0
            # Random vertex switches preserve cycle parity differences.
            colors = [rng.randrange(2) for i in range(n)]
            E = {(i,j):v^colors[i]^colors[j] for (i,j),v in E.items()}
            result = solve(n,E)
            assert result==brute(n,E)
            checked += 1
    print('weighted spectra checked',checked)
    for n in (4,6):
        E = {(i,j):int(i==0 and j==1) for i in range(n) for j in range(n)}
        W = witness(n,E,1)
        assert len(W)==n and len({j for i,j in W})==n and sum(E[e] for e in W)==1
    E = {(i,i):0 for i in range(7)}
    E.update({(i,(i+1)%6):int(i==5) for i in range(6)})
    assert witness(7,E,1)==sorted(e for e in E if e[0]!=e[1] or e[0]==6)

