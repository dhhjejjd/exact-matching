"""Run with NetworkX 3.x and integer.py in this directory."""
from itertools import combinations, product
from integer import cycles, val, nodes, prune, remove, end_search, subset, extreme


def interior(V,w,A,B,k,D):
    """Supplied extremizers, local promise D and both margins >= 320 D^2."""
    a,b = val(A,w),val(B,w)
    assert D>=1 and min(k-a,b-k)>=320*D*D
    C = list(cycles(A,B))
    gains = [val(B&c,w)-val(A&c,w) for c in C]
    assert all(0<=x<=D for x in gains)
    d,ids = prune(gains,D)
    h = (d-1)*D
    for size in range(min(len(ids),2*h//d)+1):
        for bad in combinations(ids,size):
            clean = [i for i in ids if i not in bad]
            fixed = frozenset(e for i in clean for e in C[i]&A)
            U = nodes(fixed)
            for M in end_search(set(V)-U,remove(w,U),h):
                Y = fixed|M
                y = val(Y,w)
                if y>a+h or (k-y)%d:
                    continue
                pick = subset([gains[i] for i in clean],k-y)
                if pick is not None:
                    for j in pick:
                        Y ^= C[clean[j]]
                    return Y
    return None


def solve(V,w,A,B,k,D):
    V = set(V)
    for F,high in ((A,False),(B,True)):
        assert nodes(F)==V and len(F)*2==len(V)
        assert val(F,w)==val(extreme(V,w,high),w)
    a,b = val(A,w),val(B,w)
    h = min(k-a,b-k)
    if h<0:
        return None
    if h>=320*D*D:
        return interior(V,w,A,B,k,D)
    return next((M for M in end_search(V,w,h,b-k<k-a) if val(M,w)==k),None)


def all_pm(V,w):
    if not V:
        yield frozenset()
        return
    u = min(V)
    for v in sorted(V-{u}):
        if (u,v) in w:
            for M in all_pm(V-{u,v},w):
                yield M|{(u,v)}


def audit(V,w,moduli):
    # On six vertices any two distinct perfect matchings differ on one cycle.
    assert len(V)<=8
    P = list(all_pm(set(V),w))
    W = {M:val(M,w) for M in P}
    lo,hi = min(W.values()),max(W.values())
    radius = {F:max([0]+[abs(W[F]-W[M]) for M in P
                         if M!=F and (len(V)<=6 or len(list(cycles(F,M)))==1)]) for F in P}
    count = 0
    for A,B in product(P,repeat=2):
        if W[A]!=lo or W[B]!=hi:
            continue
        da,db = radius[A],radius[B]
        C = list(cycles(A,B))
        for d in moduli:
            for r in {x%d for x in W.values()}:
                T = [M for M in P if W[M]%d==r]
                score = lambda M:(len(M-(A|B)),W[M],len(M-A))
                best = min(map(score,T))
                for Y in T:
                    if score(Y)!=best:
                        continue
                    count += 1
                    assert W[Y]-lo<=(d-1)*da
                    broken = 0
                    for c in C:
                        g = val(B&c,w)-val(A&c,w)
                        if A&c<=Y:
                            continue
                        if B&c<=Y:
                            assert g%d
                        else:
                            broken += g
                    assert broken<=(d-1)*(da+db)
    return count


def ladder(n):
    # Column i has endpoints 4i,4i+1 and internal vertices 4i+2,4i+3.
    w,A,B,X,Y = {},set(),set(),set(),set()
    for i in range(n):
        u = 4*i
        direct,mid = (u,u+1),(u+2,u+3)
        w[direct] = w[mid] = 0
        A.update([direct,mid])
        X.add(mid)
        Y.add(mid)
        if i in (0,n-1):
            Y.add(direct)
        for j in (0,1):
            e = (u+j,u+j+2)
            B.add(e)
            w[e] = 1
            if i+1<n:
                f = (u+j,u+j+4)
                (X if i%2==0 else Y).add(f)
                w[f] = int(i%2==0 or j==0)
    return (w,*map(frozenset,(A,B,X,Y)))


def bypass(n):
    w = {(i,i+2*n):0 for i in range(2*n)}
    for i in range(n):
        w[i,2*n+i+n] = w[i+n,2*n+i] = 1
        w[i,2*n+(i+1)%n] = int(i==0)
    return w


if __name__=='__main__':
    E = list(combinations(range(6),2))
    count = sum(audit(range(6),dict(zip(E,bits)),range(1,5))
                for bits in product(range(2),repeat=len(E)))
    print('K6 minimizers checked',count)
    from random import Random
    rng = Random(337)
    total = 0
    for trial in range(500):
        w = {e:rng.randrange(-2,4) for e in combinations(range(8),2)
             if e[0]^1==e[1] or rng.random()<0.48}
        total += audit(range(8),w,range(1,7))
    print('eight vertex minimizers checked',total)
    w,A,B,X,Y = ladder(6)
    P = list(all_pm(set(range(24)),w))
    assert X in P and Y in P and len(list(cycles(X,Y)))==1
    assert val(X,w)-val(Y,w)==4
    for F,bound in ((A,2),(B,3)):
        assert max(abs(val(F,w)-val(M,w)) for M in P
                   if len(list(cycles(F,M)))==1)==bound
    assert val(solve(range(24),w,A,B,1,3),w)==1
    for n in range(3,10):
        w = bypass(n)
        P = list(all_pm(set(range(4*n)),w))
        assert len(P)==2**n+1
        assert {val(M,w) for M in P}=={1}|set(range(0,2*n+1,2))
        A = min(P,key=lambda M:val(M,w))
        assert max(val(M,w) for M in P if len(list(cycles(A,M)))==1)==2
    # A single connected ladder. Even interior target uses only the cube.
    w,A,B,X,Y = ladder(2880)
    M = interior(range(11520),w,A,B,2880,3)
    assert nodes(M)==set(range(11520)) and len(M)==5760 and val(M,w)==2880
    print('ladder, bypass and interior witness OK')
