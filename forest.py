"""Exact counts on alternating cycles with blue links. Run beside uniform.py for tests.
Vertex numbers in cycle c are 2*q*c through 2*q*c+2*q-1.
Input links are pairs of vertex IDs. All links are blue.
"""
from math import factorial


def haf(A):
    """Integer scaled trace formula, order 2r. No rounding."""
    r = len(A)//2
    total = 0
    for mask in range(1<<r):
        I = [i for i in range(2*r) if mask>>(i//2)&1]
        rows = range(len(I))
        M = [[A[i][j^1] for j in I] for i in I]
        P = M
        tr = [0]
        d = [1]
        for t in range(1,r+1):
            tr.append(sum(P[i][i] for i in rows))
            val,scale = 0,1
            for k in range(1,t+1):
                val += scale*tr[k]*d[t-k]
                scale *= 2*(t-k)
            d.append(val)
            if t<r:
                P = [[sum(x*y for x,y in zip(row,col)) for col in zip(*M)]
                     for row in P]
        total += (-1)**(r-len(I)//2)*d[r]
    ans,rem = divmod(total,(1<<r)*factorial(r))
    assert not rem and ans>=0
    return ans


def kernel(cycles,q,links,X,forced):
    """Return the outside factor and symmetric matrix evaluated at X."""
    L = 2*q
    seen = set()
    parent,roots,odd = {},[],[]
    for x,y in links:
        assert 0<=x<L*cycles and 0<=y<L*cycles and x!=y
        assert x not in seen and y not in seen
        seen.update((x,y))
        if x%2==1 and y%2==0:
            x,y = y,x
        assert all(v%2 or v%L==0 for v in (x,y))
        if x%2:
            odd.append((x,y))
        elif y%2:
            parent[x//L] = (y//L,(y%L)//2)
        else:
            roots.extend([x//L,y//L])
    rid = {v:i for i,v in enumerate(roots)}
    tree = [set() for _ in roots]
    loops = set()
    for v in range(cycles):
        path = []
        while v in parent and v not in path:
            path.append(v)
            v = parent[v][0]
        if v in rid:
            tree[rid[v]].add(path[0] if path else v)
        elif v in parent:
            loops.add(tuple(sorted(path[path.index(v):])))
    D = 1+X**q
    def idle(S):
        return 0 if S & forced else D**len(S)
    outside = idle(set(range(cycles)).difference(*tree,*loops))
    for C in loops:
        outside *= idle(set(C))+X**sum(parent[v][1] for v in C)
    n = len(roots)
    A = [[0]*n for _ in range(n)]
    for i in range(0,n,2):
        A[i][i+1] = A[i+1][i] = idle(tree[i]|tree[i+1])

    def route(x):
        v,t = x//L,(x%L)//2
        path = {v}
        while v in parent:
            v,a = parent[v]
            t += a
            if v in path:
                return None,None,None
            path.add(v)
        return rid.get(v),path,t

    for x,y in odd:
        i,a,u = route(x)
        j,b,v = route(y)
        if i is not None and j is not None and i!=j:
            A[i][j] += X**(u+v)*idle((tree[i]-a)|(tree[j]-b))
            A[j][i] = A[i][j]
    return outside,A


def count(cycles,q,links):
    """All nonzero coefficients by exact base expansion."""
    bits = 2*q*cycles+len(links)+1
    X = 1<<bits
    L = 2*q
    evens = [[] for _ in range(cycles)]
    for e,link in enumerate(links):
        for x in link:
            if x%2==0:
                evens[x//L].append((x%L,e))
    branch = sorted({e for row in evens if len(row)>1 for x,e in row})
    total = 0
    for mask in range(1<<len(branch)):
        skip = {e for i,e in enumerate(branch) if not mask>>i&1}
        relabel,forced = {},set()
        units = 0
        for c,row in enumerate(evens):
            cuts = sorted(x for x,e in row if e not in skip)
            if not cuts:
                units += 1  # isolated idle cycle
                continue
            for start,end in zip(cuts,cuts[1:]+[cuts[0]+L]):
                if len(row)>1:
                    forced.add(units)
                for x in range(start,end):
                    relabel[c*L+x%L] = units*L+x-start
                units += 1
        new = [(relabel[x],relabel[y]) for e,(x,y) in enumerate(links)
               if e not in skip and x in relabel and y in relabel]
        factor,A = kernel(units,q,new,X,forced)
        total += factor*haf(A)
    ans = {}
    for w in range(q*cycles+1):
        if total%X:
            ans[w] = total%X
        total >>= bits
    assert not total
    return ans


def test():
    from uniform import spectrum,reduce_em
    from random import Random
    from itertools import combinations
    rng = Random(317)
    def check(c,q,links):
        L = 2*q
        E = [(v,v-v%L+(v+1)%L,v%2) for v in range(L*c)]
        E.extend((x,y,0) for x,y in links)
        assert count(c,q,links)==spectrum(L*c,E)
    for _ in range(300):
        c,q = rng.randint(1,9),rng.randint(3,6)
        L = 2*q
        sockets = [i for i in range(c*L) if i%L==0 or i%2]
        rng.shuffle(sockets)
        links = []
        while len(sockets)>=2:
            u,v = sockets.pop(),sockets.pop()
            if u//L!=v//L or abs(u-v) not in (1,L-1):
                links.append((u,v))
        check(c,q,links)
    for _ in range(120):
        c,q = rng.randint(1,5),rng.randint(2,5)
        L = 2*q
        sockets = list(range(c*L))
        rng.shuffle(sockets)
        links = []
        while len(sockets)>=2 and len(links)<6:
            u,v = sockets.pop(),sockets.pop()
            if u//L!=v//L or abs(u-v) not in (1,L-1):
                links.append((u,v))
        check(c,q,links)
    # Two roots, two branches to the same root, a directed cycle and a sink.
    check(8,4,[(0,8),(16,3),(24,5),(17,25),(19,9),(32,35),
               (40,51),(48,43),(41,57)])
    for m in (2,4):
        for mask in range(1<<(m*(m-1)//2)):
            E = [(i,j,(mask>>b)&1) for b,(i,j) in enumerate(combinations(range(m),2))]
            for t in range(m//2+1):
                n,G,H = reduce_em(m,E,t)
                links = [(x,y) for x,y,z in G[n:]]
                assert count(2*m+1,8*m,links)==spectrum(n,G)
    for r in range(1,6):
        for _ in range(10):
            A = [[0]*(2*r) for i in range(2*r)]
            for i,j in combinations(range(2*r),2):
                A[i][j] = A[j][i] = rng.randrange(10)
            def brute(S):
                if not S:
                    return 1
                a = min(S)
                return sum(A[a][b]*brute(S-{a,b}) for b in S-{a})
            assert brute(set(range(2*r)))==haf(A)
    print("421 direct cases, 196 reduction round trips and 50 hafnian checks passed")


if __name__=="__main__":
    test()
