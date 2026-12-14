"""Finite checks of the adaptive difference-list obstruction. Python 3."""
from itertools import combinations, permutations, product
from random import Random


def route(P):
    # Changes from the idle matching. Split-node idle edges are tagged v.
    if not P:
        return set()
    return {('v',i,x) for i,x in enumerate(P)} | {
        ('e',i-1,x,y) for i,(x,y) in enumerate(zip((-1,)+P,P+(-1,)))}


def survival(w,L,B):
    paths = [()]+list(product(range(w),repeat=L))
    configs = [route(p) for p in paths]
    cuts = [i for i in range(L-1) if (i+1)%B]
    freezes = list(product(permutations(range(w)),repeat=len(cuts)))
    bad = []
    for sig in freezes:
        bad.append({('e',i,x,y) for i,p in zip(cuts,sig)
                    for x,y in product(range(w),repeat=2) if p[x]!=y})
    peak = 0
    for X,Y in combinations(configs,2):
        diff = X^Y
        assert any(e[0]=='v' for e in diff)
        peak = max(peak,sum(diff.isdisjoint(T) for T in bad))
    assert 0<peak*w**(B-1)<=len(freezes)
    print((w,L,B),"maximum surviving freezes",peak,"of",len(freezes))


def graph(w,L):
    # Bipartition labels are separate, starting at zero on each side.
    n = 3*w
    adj = [[] for _ in range(n)]
    for i,j in product(range(3*w),repeat=2):
        same = i//3==j//3
        red = int((i==0 and same) or (i==1 and not same))
        if not same:
            adj[i].append((j,red))
            continue
        prev = [i]
        for h in range(L):
            layer = list(range(n,n+w))
            n += w
            adj.extend([[(v,0)] for v in layer])
            for a,b in product(prev,layer):
                adj[a].append((b,red if h==0 else 0))
            prev = layer
        for a in prev:
            adj[a].append((j,0))
    return adj


def check_graph():
    # Enumerate all perfect matchings by choosing the least available degree.
    w,L = 2,1
    adj = graph(w,L)
    counts = [0,0,0]
    covered = set()
    def visit(rows,cols,F,r):
        if not rows:
            counts[r] += 1
            if r==1:
                covered.update(F)
            return
        a = min(rows,key=lambda u:sum(v in cols for v,z in adj[u]))
        for b,z in adj[a]:
            if b in cols:
                visit(rows-{a},cols-{b},F+[(a,b)],r+z)
    V = set(range(len(adj)))
    visit(V,V,[],0)
    expected = [0,0,0]
    for p in permutations(range(3*w)):
        expected[int(p[0]<3)+int(p[1]>=3)] += w**(L*sum(i//3==j//3 for i,j in enumerate(p)))
    assert counts==expected and min(counts)>0
    assert len(covered)==sum(map(len,adj))
    print("actual graph counts",counts)


def check_signs():
    rng = Random(0)
    w,L = 2,2
    adj = graph(w,L)
    # One arbitrary path per diagonal macro edge, all other split nodes idle.
    paths = [tuple(rng.randrange(w) for _ in range(L)) for _ in range(9*w)]
    perms = list(permutations(range(3)))
    for _ in range(20):
        S = {(i,j):rng.choice([-1,1]) for i,row in enumerate(adj) for j,z in row}
        T = {}
        for f,g in product(range(6),repeat=2):
            p = list(range(len(adj)))
            for h,k in enumerate([f,g]):
                for i,j in enumerate(perms[k]):
                    e = 9*h+3*i+j
                    u = h*3+i
                    for l,x in enumerate(paths[e]):
                        v = 3*w+(e*L+l)*w+x
                        p[u] = v
                        u = v
                    p[u] = h*3+j
            assert sorted(p)==list(range(len(p)))
            sign = (-1)**sum(a>b for a,b in combinations(p,2))
            for i,j in enumerate(p):
                sign *= S[i,j]
            T[f,g] = sign
        assert all(T[i,j]*T[0,0]==T[i,0]*T[0,j] for i,j in T)
        choices = list(combinations(range(6),2))
        live = sum(sum(T[i,j] for i,j in product(X,Y))!=0
                   for X,Y in product(choices,repeat=2))
        assert live<=100
    print("20 signings passed")


if __name__=="__main__":
    survival(3,4,2)
    survival(2,6,3)
    check_graph()
    check_signs()
