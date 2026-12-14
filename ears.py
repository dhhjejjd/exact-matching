"""Finite geometry and modular-lift checks for ears.md, standard Python 3."""
from itertools import combinations, permutations, product
from collections import Counter
from random import Random


def arcs(path):
    return list(zip(path,path[1:]))


def adjacent(C,others):
    # Compare two permutations on all rows, ignoring fixed points.
    a,b = dict(arcs(C)),{}
    for F in others:
        assert not b.keys() & set(F)
        b.update(arcs(F))
    U = set(a)|set(b)
    inv = {b.get(i,i):i for i in U}
    pi = {i:inv[a.get(i,i)] for i in U if a.get(i,i)!=b.get(i,i)}
    v = next(iter(pi))
    while v in pi:
        v = pi.pop(v)
    assert not pi


def chain(C,P,R):
    pos = {v:i for i,v in enumerate(P)}
    blocks = []
    for i,v in enumerate(R):
        if v not in pos:
            continue
        if blocks and blocks[-1][1]==i-1 and pos[v]==pos[R[i-1]]+1:
            blocks[-1][1] = i
        else:
            blocks.append([i,i])
    cycles = []
    for (_,i),(j,_) in zip(blocks,blocks[1:]):
        assert pos[R[j]]<pos[R[i]]
        F = P[pos[R[j]]:pos[R[i]]+1]+R[i+1:j+1]
        assert F[0]==F[-1] and len(set(F))==len(F)-1
        cycles.append(F)
    assert sum((Counter(arcs(F)) for F in cycles),Counter())==Counter(arcs(P)+arcs(R))
    for subset in [cycles[::2],cycles[1::2]]:
        for k in range(len(subset)+1):
            adjacent(C,subset[:k])
    return len(cycles)


def geometry():
    # Fixed shared prefix and suffix, plus two disjoint detours.
    # Enumerate all possible return orders on their vertices.
    P,Q = [0,1,2,3,4],[0,5,6,7,4]
    U = [8]+P+[9]
    V = [8]+Q+[9]
    dag = set(arcs(U)+arcs(V))
    reach = {(i,j) for T in (U,V) for i,j in combinations(T,2)}
    stats = Counter()
    for k in range(9):
        for mid in permutations([1,2,3,5,6,7,8,9],k):
            R = [4]+list(mid)+[0]
            # Any forward shortcut must already have external cost zero.
            if any((R[i],R[j]) in reach and any(e not in dag for e in arcs(R[i:j+1]))
                   for i,j in combinations(range(len(R)),2)):
                continue
            for T,S in [(U,P),(V,Q)]:
                stats[chain(T+[10,8],S,R)] += 1
    assert max(stats)==4
    return stats


def ear_weights(cost,m,d):
    """Directed arc cost dictionary after contracting the reference matching."""
    if m<=6*d or d<1:
        raise ValueError('need m>6d>0')
    def path(E,u,v):
        paths = {u:[u]}
        queue = [u]
        for i in queue:
            if i==v:
                return paths[i]
            for a,b in E:
                if a==i and b not in paths:
                    paths[b] = paths[i]+[b]
                    queue.append(b)
        return None
    z = {}
    remaining = set(cost)
    while remaining:
        u,v = min(remaining)
        if path(cost,v,u) is None:
            remaining.remove((u,v))
            continue
        old = {u}
        H = set()
        while True:
            for i,j in sorted(remaining):
                if i not in old:
                    continue
                back = path(cost,j,i)
                if back is None:
                    continue
                ear = [(i,j)]
                for a,b in arcs(back):
                    if a in old:
                        break
                    ear.append((a,b))
                t = ear[-1][1]
                W = arcs(path(H,t,i))
                label = (sum(cost[e] for e in ear+W)+m//2)%m-m//2
                if abs(label)>d:
                    raise ValueError('promise violated')
                for e in ear:
                    z[e] = 0
                    remaining.remove(e)
                    old.update(e)
                z[i,j] = label-sum(z[e] for e in W)
                H.update(ear)
                break
            else:
                break
    return {e:z.get(e,0) for e in cost}


def lift(W,m,d):
    # Complete bipartite test instance, identity reference.
    from fractions import Fraction
    n = len(W)
    def residue(t):
        return (t+m//2)%m-m//2
    def step(p,q):
        inv = {j:i for i,j in enumerate(q)}
        left = {i for i in range(n) if p[i]!=q[i]}
        total = 0
        while left:
            i = next(iter(left))
            cost = 0
            while i in left:
                left.remove(i)
                cost += W[i][q[i]]-W[i][p[i]]
                i = inv[p[i]]
            if abs(residue(cost))>d:
                raise ValueError('outside promise')
            total += residue(cost)
        return total
    F = list(permutations(range(n)))
    z = {p:step(F[0],p) for p in F}
    for p,q in combinations(F,2):
        step(p,q)
    edge = ear_weights({(i,j):W[i][j]-W[i][i] for i in range(n)
                        for j in range(n) if i!=j},m,d)
    for p in F:
        assert sum(edge.get((i,v),0) for i,v in enumerate(p))==z[p]
    basis = {}
    for p in F:
        row = [Fraction(j==v) for v in p for j in range(n)]+[Fraction(z[p])]
        for i,b in sorted(basis.items()):
            if row[i]:
                row = [x-row[i]*y for x,y in zip(row,b)]
        i = next((j for j,x in enumerate(row) if x),None)
        if i is not None:
            assert i<n*n
            basis[i] = [x/row[i] for x in row]
    for p,q in combinations(F,2):
        assert z[q]-z[p]==step(p,q)
    return True


if __name__=='__main__':
    print('cycle counts',geometry())
    count = 0
    # Gauge-fix first row and column to zero.
    for values in product(range(-2,3),repeat=4):
        W = [[0]*3,[0,*values[:2]],[0,*values[2:]]]
        try:
            count += lift(W,13,2)
        except ValueError as e:
            assert str(e)=='outside promise'
    print('accepted 3x3',count)
    rng = Random(12)
    for _ in range(20):
        W = [[rng.randrange(2)+25*rng.randrange(30) for j in range(4)] for i in range(4)]
        assert lift(W,25,4)
    # Coupled gains 1,11,12 on K3,3 with a single row of nonzero
    # weights.
    assert lift([[0,1,12],[0,0,0],[0,0,0]],11,1)

    for _ in range(200):
        D = {(i,j):rng.randrange(-1,2)+109*rng.randrange(-5,6)
             for i in range(9) for j in range(9) if i!=j and rng.random()<.22}
        Z = ear_weights(D,109,18)
        # On each simple cycle the raw small arc representatives already lift.
        def walk(path):
            u = path[-1]
            if (u,path[0]) in D:
                C = arcs(path+[path[0]])
                assert sum(Z[e] for e in C)==sum((D[e]+54)%109-54 for e in C)
            for v in range(path[0]+1,9):
                if v not in path and (u,v) in D:
                    walk(path+[v])
        for root in range(9):
            walk([root])
    print('sparse ear checks passed')
