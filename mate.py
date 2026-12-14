"""Exact matching with mate conflicts. Python 3.10+, simple graphs.
E maps sorted endpoint pairs to bits; M pairs 2i with 2i+1.
"""
from collections import defaultdict,Counter
from functools import lru_cache
from random import Random


def sign(a,b):
    return (-1)**sum((a>>(i+1)).bit_count() for i in range(b.bit_length()) if b>>i&1)


def solve(n,E,ref=None,stats=None):
    V = range(2*n)
    if ref is None:
        ref = [E[i,i+1] for i in V if not i%2]
    W = {}
    for (i,j),r in E.items():
        W[i,j^1] = W[j,i^1] = r
    adj = [[j for j in V if (i,j) in W] for i in V]
    def bit(i,j):
        return W[i,j]^ref[i//2]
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
    ds = [bfs(i) for i in V]
    g = min(ds[i].get((i,1),n+1) for i in V)
    if g>n:
        return {}
    L = n-g
    if stats is not None:
        stats['L'] = L
    if g<=2*L:
        @lru_cache(None)
        def dp(S):
            if not S:
                return {0}
            j = S.bit_length()-1
            return {W[j,i^1]+r for i in range(j) if S>>i&1 and (i,j) in E
                    for r in dp(S^(1<<j)^(1<<i))}
        return {r:1 for r in dp((1<<(2*n))-1) if (r-sum(ref))%2}
    dist = [[min(ds[i].get((j,p),n+1) for p in (0,1)) for j in V] for i in V]
    ball = [sum(1<<j for j in V if dist[i][j]+dist[j][i]<=2*L) for i in V]
    if any(x.bit_count()>24*L+4 for x in ball):
        return {}
    conflict = [sum(1<<j for j in V if dist[i][j^1]+dist[j^1][i]<=L) for i in V]
    def frontier(s,h):
        first,last = {},{}
        if h is not None:
            first[s] = last[s] = 0
        for i in V:
            for p in (0,1):
                a = (ds[s].get((i,p),n+1) if h is None else
                     1+ds[h].get((i,p^bit(s,h)),n+1))
                b = n-ds[i].get((s,p^1),n+1)
                if a<=b:
                    first[i] = min(first.get(i,n),a)
                    last[i] = max(last.get(i,0),b)
        end = {i:max((last[j] for j in last if conflict[i]>>j&1),default=-1)
               for i in first}
        return [sum(1<<i for i in first if first[i]<=t<end[i]) for t in range(n)]
    def branches(s):
        return [(h,frontier(s,h)) for h in adj[s] if h!=s]
    roots = sorted((max((x.bit_count() for _,F in R for x in F),default=0),s,R)
                   for s in V if not s%2 for R in [branches(s)])[:L+1]
    if stats is not None:
        stats['width'] = roots[-1][0]
        stats['plain'] = sorted(max(x.bit_count() for x in frontier(s,None))
                                for s in V if not s%2)[L]
    def pairs(S):
        return S | ((S&even)<<1) | ((S&odd)>>1)
    even = sum(1<<i for i in V if not i%2)
    odd = even<<1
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
        return {(1<<a,1<<b,W[i,j]):(i//2+1)**(a+b) for a in range(L) for b in range(L)}
    @lru_cache(None)
    def factor(excluded,through):
        # All short cycles avoiding excluded; if through>=0, only those
        # through this pair, with negative sign for the inverse.
        sums = defaultdict(dict)
        for i in ([through] if through>=0 else range(0,2*n,2)):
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
    forbidden = 0
    def run(s,h,F,forbidden):
        B = ball[s]
        states = {(s,0,1<<s,1<<s,0,0):factor(3<<s,-1)}
        for length in range(1,n+1):
            nxt = defaultdict(dict)
            for (v,p,U,H,T,r),A in states.items():
                seen = pairs(U|H|T)
                for j in ([h] if length==1 else adj[v]):
                    b = 1<<j
                    t,q = r+W[v,j],p^bit(v,j)
                    if j==s:
                        if q and length>=g:
                            mask = (1<<(n-length))-1
                            for (a,c,y),z in A.items():
                                if a==c==mask:
                                    ans[t+y] += z
                        continue
                    if length==n or b&(forbidden|seen):
                        continue
                    Y = mul(A,factor(seen,j&~1))
                    add(nxt[j,q,(U&ball[j])|b,H|(b&B),(T|b)&F[length],t],Y)
            states = nxt
    for _,s,R in roots:
        for h,F in R:
            run(s,h,F,forbidden)
        forbidden |= 3<<s
    return {k:v for k,v in ans.items() if v}


def witness(n,E,k):
    ref = [E[i,i+1] for i in range(0,2*n,2)]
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
    ref = sum(E[i,i+1] for i in range(0,2*n,2))
    ans = Counter()
    def rec(S,P,r):
        if S:
            i = min(S)
            for j in S-{i}:
                if (i,j) in E:
                    rec(S-{i,j},P|{i:j,j:i},r+E[i,j])
        elif (r-ref)%2:
            unused = set(P)
            while unused:
                i = min(unused)
                C = set()
                p = 0
                while i in unused:
                    j = P[i]
                    p ^= E[min(i,j),max(i,j)]^E[i&~1,i|1]
                    C.add(i//2)
                    unused.difference_update((i,i^1))
                    i = j^1
                if p:
                    Y = set(range(n))-C
                    z = 1
                    for a in Y:
                        for b in Y:
                            if a<b:
                                z *= (a-b)**2
                    ans[r] += z
                    break
    rec(set(range(2*n)),{},0)
    return dict(ans)


if __name__=='__main__':
    rng = Random(814)
    counts = Counter()
    for n in range(3,10):
        for trial in range(160):
            g = n-rng.randrange((n-1)//3+1)
            E = {(i,i+1):0 for i in range(0,2*n,2)}
            for i in range(g):
                E[tuple(sorted((2*i,2*((i+1)%g)+1)))] = int(i==0)
            for _ in range(n):
                e = tuple(sorted(rng.sample(range(2*n),2)))
                E.setdefault(e,rng.randrange(2) if trial%3==0 else 0)
            c = [rng.randrange(2) for i in range(2*n)]
            E = {(i,j):v^c[i]^c[j] for (i,j),v in E.items()}
            stats = {}
            out = solve(n,E,stats=stats)
            expected = brute(n,E)
            assert set(out)==set(expected)
            if 'width' in stats:
                assert out==expected
                counts[stats['L'],bool(stats['width'])] += 1
                if trial%30==0:
                    for k in out:
                        A = witness(n,E,k)
                        assert len(set(sum(A,())))==2*n and len(A)==n and sum(E[e] for e in A)==k
    print('weighted checks by (L, positive width)',counts)
    # Two triangles joined by M. Odd closed walks but no odd flip.
    E = {(0,1):0,(2,3):0,(4,5):0,(0,2):1,(0,3):0,(1,4):0,(1,5):0}
    assert not solve(3,E)
    # Dropping the frontier produces a spurious k=1 here.
    E = {(0,1):0,(4,5):1,(2,3):0,(6,7):1,(0,5):1,(3,4):0,
         (1,2):1,(1,3):1,(2,5):1,(1,5):0,(0,2):1,(2,4):0}
    assert solve(4,E)==brute(4,E)=={3:2} and witness(4,E,1) is None
    for n in (5,8,13,20):
        E = {(i,i+1):0 for i in range(0,2*n,2)}
        for i in range(n):
            for a in (0,1):
                for b in (0,1):
                    E[tuple(sorted((2*i+a,2*((i+1)%n)+b)))] = int(i==0)
        stats = {}
        assert solve(n,E,stats=stats)=={1:2**n}
        assert stats['width']==0 and stats['plain']>=n-2
        print(n,stats)
    for m in (5,8,12,18):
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
        stats = {}
        solve(n,E,stats=stats)
        assert stats['L']==2 and 2*stats['width']>=m-1
        print('two gates',n,stats)

