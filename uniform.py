"""Uniform-cycle reduction for Exact Matching. Python 3, standard library."""
from collections import Counter
from functools import lru_cache
from itertools import combinations


def reduce_em(m, edges, target):
    """Input: even order, simple edge triples (u,v,red_bit), target.
    Return output order, edge triples, midpoint. Vertices start at zero.
    The consecutive pairs (0,1), (2,3), ... give the auxiliary pairing.
    """
    assert m>=2 and m%2==0 and 0<=target<=m//2
    q = 8*m
    n = 2*q*(2*m+1)
    out = []
    def vertex(c,i):
        return 2*q*c+i
    def socket(c,t):
        assert 0<=t<q
        return vertex(c,2*t+1)
    def link(x,y):
        out.append((x,y,0))
    for c in range(2*m+1):
        for i in range(2*q):
            out.append((vertex(c,i),vertex(c,(i+1)%(2*q)),i%2))
    for u,v,z in edges:
        if u>v:
            u,v = v,u
        assert 0<=u<v<m and z in (0,1)
        d = (u+v)%m
        t = q//4+2+z*(q//2)
        link(socket(u,t+d),socket(v,t-d))
    for p in range(m//2):
        start = vertex(2*p,0)
        t = (q//4 if p<target else 3*q//4)+2
        chain = [(m+2*p,t),(m+2*p+1,t)]
        if p==0:
            chain[0] = (m,t-1)
            chain.append((2*m,1))
        for c,s in chain:
            link(start,vertex(c,0))
            start = socket(c,s)
        link(start,vertex(2*p+1,0))
    return n,out,n//4


def spectrum(n,E):
    """Independent vertex deletion recurrence on the actual graph."""
    adj = [[] for _ in range(n)]
    for u,v,z in E:
        adj[u].append((1<<v,z))
        adj[v].append((1<<u,z))
    @lru_cache(None)
    def rec(mask):
        if not mask:
            return {0:1}
        bit = mask & -mask
        left = mask ^ bit
        ans = Counter()
        for b,z in adj[bit.bit_length()-1]:
            if left & b:
                for w,r in rec(left^b).items():
                    ans[w+z] += r
        return ans
    ans = rec((1<<n)-1)
    rec.cache_clear()
    return ans


def test(m,E,K):
    n,G,H = reduce_em(m,E,K)
    q = 8*m
    assert H*4==n and len({tuple(sorted((u,v))) for u,v,z in G})==len(G)
    assert max(Counter(v for e in G for v in e[:2]).values())<=3
    assert all(z==0 for u,v,z in G[n:])
    ends = [x//2 for u,v,z in G[n:] for x in (u,v)]
    assert len(ends)==len(set(ends))
    assert all(G[i]==(i,i+1 if (i+1)%(2*q) else i+1-2*q,i%2)
               for i in range(n))
    got = spectrum(n,G)
    want = spectrum(m,E)
    assert min(got)==0 and max(got)==2*H and got[0]==got[2*H]==1
    assert {w:r for w,r in got.items() if (w-H)%q==0}=={
        H+q*(w-K):r for w,r in want.items()}
    assert got[H]==want.get(K,0)


if __name__=="__main__":
    count = 0
    for m in (2,4):
        for mask in range(1<<(m*(m-1)//2)):
            E = [(a,b,(mask>>i)&1) for i,(a,b) in enumerate(combinations(range(m),2))]
            for K in range(m//2+1):
                test(m,E,K)
                count += 1
    for E in [[],[(0,1,1),(0,2,0),(0,3,1)],[(0,1,0),(2,3,1)],
              [(0,2,1),(1,3,0),(0,1,1),(3,2,1)]]:
        for K in range(3):
            test(4,E,K)
            count += 1
    print(count,"full graph spectrum checks passed")
