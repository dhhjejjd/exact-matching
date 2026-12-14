"""Exact matching literal lower bound. Standard library only."""
from itertools import combinations
from random import Random


def instance(m):
    n,w = 2*m+1,m+1
    V = set(range(n*w))
    E = {(i,j) for i in V for j in V if i==j or
         (i//w-j//w)%n in (1,n-1)}
    Y = {(i,(i+w)%len(V) if i%w==0 else i) for i in V}
    return V,E,Y


def close(m,F,D):
    # The tour uses layer zero. Each selected index marks a forward step.
    n,w = 2*m+1,m+1
    H,blocked = set(),set()
    for i,j in F:
        if i!=j:
            H.add(i//w)
        else:
            blocked.add(i)
    for i,j in D:
        if i%w or j%w:
            blocked.update((i,j))
        else:
            H.add(i//w)
    mate = {}
    for a in H:
        if (a-1)%n in H:
            continue
        i = a
        back = []
        while i in H:
            j = (i+1)%n
            mate[i*w] = j*w
            if i!=a:
                back.append(next(i*w+t for t in range(1,w) if i*w+t not in blocked))
            i = j
        path = [i*w]+back[::-1]+[a*w]
        mate.update(zip(path,path[1:]))
    return {(i,mate.get(i,i)) for i in range(n*w)}


def check(m,V,E,Y,F,D):
    M = close(m,F,D)
    assert F<=M<=E and not M&D
    assert len(M)==len(V) and {i for i,j in M}=={j for i,j in M}==V
    assert sum(i!=j for i,j in M)<=2*(len(F)+len(D))


def optimum_loss(V,E,F,D):
    # Independent subset DP assigning rows in order.
    dp = {0:0}
    fixed = dict(F)
    for i in sorted(V):
        nxt = {}
        for j in V:
            if (i,j) not in E-D or fixed.get(i,j)!=j:
                continue
            for mask,x in dp.items():
                if mask>>j&1:
                    continue
                b = mask|(1<<j)
                nxt[b] = min(nxt.get(b,len(V)+1),x+(i!=j))
        dp = nxt
    return min(dp.values())


if __name__=='__main__':
    for m in (1,2):
        V,E,Y = instance(m)
        count = 0
        for t in range(m+1):
            for S in combinations(sorted(E),t):
                check(m,V,E,Y,set(S)&Y,set(S)-Y)
                count += 1
        for t in range(m+2):
            w = m+1
            F = {(i*w,(i+1)*w) for i in range(t)}
            assert optimum_loss(V,E,F,set())==min(2*t,2*m+1)
        print('m',m,'literal sets',count,'segment DP OK')
    rng = Random(403)
    for m in (3,5,9,17):
        V,E,Y = instance(m)
        pool = sorted(E)
        special = sorted(Y|{(j,i) for i,j in Y}|{(i,i) for i in V})
        for _ in range(500):
            S = set(rng.sample(special,rng.randrange(m+1)))
            S.update(rng.sample(pool,m-len(S)))
            check(m,V,E,Y,S&Y,S-Y)
    print('2000 mixed tests OK')
