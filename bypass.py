"""One-sided integer interpolation. Requires integer.py and NetworkX 3.x."""
from itertools import combinations
from math import lcm
from integer import extreme, cycles, val, end_search, subset, nodes, remove


def verify_budget(V,w,B,c):
    if not set(c)<=set(w) or any(type(x)!=int or x<0 for x in c.values()):
        raise ValueError('invalid charges')
    u = {e:x+c.get(e,0) for e,x in w.items()}
    if val(extreme(V,u,True),u)!=val(B,w):
        raise ValueError('edge charges can overcount loss')


def greedy(V,w,B,order):
    """Optional preprocessing. The order affects the resulting local bound."""
    u,c = dict(w),{}
    for e in order:
        if e in B or e in c:
            continue
        U = set(e)
        M = extreme(set(V)-U,remove(u,U),True)
        if M is not None:
            delta = val(B,w)-u[e]-val(M,u)
            assert delta>=0
            if delta:
                c[e] = delta
                u[e] += delta
    return c


def pinned_maxima(V,w,c,t):
    # Every charged edge costs one pin. Each residual unit costs two.
    marked = sorted(e for e in c if c[e])
    for j in range(min(t,len(marked))+1):
        for F in combinations(marked,j):
            U = nodes(F)
            if len(U)==2*j:
                for M in end_search(V-U,remove(w,U),(t-j)//2,True):
                    yield M|frozenset(F)


def solve(V,w,A,B,k,P,Q,c):
    """Local bounds P and Q are promises. Q counts pins + twice residual."""
    V = set(V)
    assert P>=1 and Q>=0
    for F,high in ((A,False),(B,True)):
        assert nodes(F)==V and len(F)*2==len(V)
        assert val(F,w)==val(extreme(V,w,high),w)
    verify_budget(V,w,B,c)
    a,b = val(A,w),val(B,w)
    if not a<=k<=b:
        return None
    L = lcm(*range(1,P+1))
    H = sum(L-i for i in range(1,P+1))
    if k-a+L<=H:
        return next((M for M in end_search(V,w,k-a) if val(M,w)==k),None)
    for M in pinned_maxima(V,w,c,(L-1)*Q):
        if val(M,w)<k or (val(M,w)-k)%L:
            continue
        C = list(cycles(A,M))
        gains = [val(M&z,w)-val(A&z,w) for z in C]
        assert all(0<=g<=P for g in gains)
        pick = subset(gains,k-a)
        assert pick is not None
        for j in pick:
            A ^= C[j]
        return A
    return None


def enumerate_pm(V,w):
    if not V:
        yield frozenset()
        return
    u = min(V)
    for v in sorted(V-{u}):
        if (u,v) in w:
            for M in enumerate_pm(V-{u,v},w):
                yield M|{(u,v)}


def local_bounds(A,B,w,c,PM):
    def adjacent(F,M):
        # Independently check connectivity of the noncommon edges.
        E = list(F^M)
        if not E:
            return False
        S = set(E.pop())
        for _ in range(len(E)):
            for i,j in E:
                if i in S or j in S:
                    S.update([i,j])
        return nodes(F^M)==S
    P,Q = 1,0
    for M in PM:
        if adjacent(A,M):
            P = max(P,val(M,w)-val(A,w))
        if adjacent(B,M):
            loss = val(B,w)-val(M,w)
            s = [c[e] for e in M if c.get(e,0)]
            Q = max(Q,len(s)+2*(loss-sum(s)))
    return P,Q


def block(n,base=0):
    # x and y transpositions, and one directed bypass.
    w,A,B,c = {},set(),set(),{}
    for j in range(n):
        x = base+j
        y = x+n
        for u,v in ((x,y),(y,x)):
            a,b = (u,u+2*n),(u,v+2*n)
            w[a],w[b] = 0,1
            A.add(a)
            B.add(b)
        e = (x,base+(j+1)%n+2*n)
        w[e] = int(j==0)
        if j==0:
            c[e] = 2*n-1
        c[x,x+2*n] = 2
    return w,frozenset(A),frozenset(B),c


def test():
    from random import Random
    rng = Random(907)
    cases = 0
    for i in range(60):
        V = set(range(8))
        w = {e:rng.randrange(2) for e in combinations(range(8),2)
             if e[0]^1==e[1] or rng.random()<0.47}
        PM = list(enumerate_pm(V,w))
        W = {M:val(M,w) for M in PM}
        A,B = min(PM,key=W.get),max(PM,key=W.get)
        c = {}
        for e in sorted(w):
            costs = [W[B]-W[M]-sum(c.get(f,0) for f in M) for M in PM if e in M]
            if costs and min(costs)>0:
                c[e] = min(costs)
        P,Q = local_bounds(A,B,w,c,PM)
        assert greedy(V,w,B,sorted(w))==c
        for k in range(W[A],W[B]+1):
            M = solve(V,w,A,B,k,P,Q,c)
            assert (M is not None)==(k in W.values())
            if M is not None:
                assert W[M]==k
            cases += 1
    print('random targets',cases)
    w,A,B,c = block(5)
    assert local_bounds(A,B,w,c,list(enumerate_pm(nodes(A),w)))==(2,1)
    assert greedy(nodes(A),w,B,list(c))==c
    bad = dict(c)
    bad[1,12] = 9
    try:
        verify_budget(nodes(A),w,B,bad)
    except ValueError:
        pass
    else:
        raise AssertionError('double charging accepted')
    # Separate components allow arbitrarily many simultaneous bypasses.
    w,A,B,c = {},frozenset(),frozenset(),{}
    for n in (3,4,5):
        u,F,G,s = block(n,len(nodes(A)))
        w.update(u)
        A,B = A|F,B|G
        c.update(s)
    for k in (7,19,24):
        M = solve(nodes(A),w,A,B,k,2,1,c)
        assert nodes(M)==nodes(A) and len(M)==len(A) and val(M,w)==k
    # Negative instance, all even values and just one odd value.
    w,A,B,c = block(4)
    assert val(solve(nodes(A),w,A,B,1,2,1,c),w)==1
    assert solve(nodes(A),w,A,B,5,2,1,c) is None
    print('budget rejection, simultaneous bypasses and absent target OK')


if __name__=='__main__':
    test()

