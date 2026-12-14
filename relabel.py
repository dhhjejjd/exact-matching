"""Finite audit of relabel.md. Uses exhaustive PMs in place of the CPM oracle.
Run with double.py and NetworkX 3.x. Costs in this checker are red counts.
"""
import networkx as nx
from itertools import combinations
from double import all_pm, prism


def mask(I):
    return sum(1<<i for i in I)


def parity(x):
    return x.bit_count()%2


def solve(rows):
    pivots = {}
    for a,b in rows:
        while a:
            i = a.bit_length()-1
            if i not in pivots:
                pivots[i] = (a,b)
                break
            v,r = pivots[i]
            a,b = a^v,b^r
        else:
            if b:
                return None
    x = 0
    for i in sorted(pivots):
        v,r = pivots[i]
        if r!=parity(v&x):
            x |= 1<<i
    return x


def oracle(n,E,M):
    mate = {a:i for i in M for a in E[i][:2]}
    arcs = []
    for i,(a,b,c,_) in enumerate(E):
        if i in M:
            continue
        for u,v in ((a,b),(b,a)):
            j = mate[v]
            x,y,d,_ = E[j]
            arcs.append((u,x+y-v,c-d,(1<<i)^(1<<j)))

    def minimum(z):
        ans = (float('inf'),0)
        for s in range(n):
            dp = {(s,0):(0,0)}
            for _ in range(n):
                nxt = {}
                for u,v,c,D in arcs:
                    p = parity(D&z)
                    for b in (0,1):
                        if (u,b) in dp:
                            val,R = dp[u,b]
                            key = v,b^p
                            if key not in nxt or nxt[key][0]>val+c:
                                nxt[key] = val+c,R^D
                dp = nxt
                if (s,1) in dp:
                    ans = min(ans,dp[s,1])
                if not dp:
                    break
        return ans
    return minimum


def feasible(T,n,E,P,M,red,minimum):
    rows = []
    while True:
        z = solve(rows)
        if z is None:
            return None
        R = next((D for D in P if parity(D&(z^red))),None)
        if R is not None:
            rows.append((R,parity(R&red)))
        else:
            d,D = minimum(z)
            if d>=T:
                return z
            rows.append((D,0))
        assert len(rows)<=len(E)+1


def joined(t):
    assert t>=3 and t%2
    E = []
    def add(u,v,c):
        E.append((u,v,int(c),int(c)))
    for i,j in sorted(nx.petersen_graph().edges):
        if (i,j)!=(2,3):
            add(i,j,(i,j) in {(0,1),(5,7),(6,9)})
    for i in range(t+1):
        add(10+2*i,11+2*i,0)
    for i,j in [(i,(i+1)%t) for i in range(t)]+[(0,t)]:
        add(10+2*i,11+2*j,1)
        add(10+2*j,11+2*i,1)
    add(2,10,1)
    add(3,11+2*t,0)
    return 12+2*t,E


def audit(t,join):
    n,E = joined(t) if join else prism(t)
    P = list(all_pm(set(range(n)),E))
    red = mask(i for i,e in enumerate(E) if e[2])
    costs = [(mask(F)&red).bit_count() for F in P]
    assert min(c for c in costs if c%2)==t
    if join:
        assert set.union(*(F for F,c in zip(P,costs) if c<=2))==set(range(len(E)))
        A = next(F for F,c in zip(P,costs) if c==t+3 and len(E)-2 not in F)
        for F,c in zip(P,costs):
            if t+3-c>2:
                assert not nx.is_connected(nx.Graph([E[i][:2] for i in A^F]))
    for M,c in zip(P,costs):
        if c:
            continue
        minimum = oracle(n,E,M)
        assert minimum(red)[0]==1
        D = [mask(F)^mask(M) for F in P]
        opt = t if join else 1
        z = feasible(opt,n,E,D,M,red,minimum)
        assert z is not None and minimum(z)[0]==opt
        assert feasible(opt+1,n,E,D,M,red,minimum) is None
    print('joined' if join else 'prism',t,len(P),'matchings, bound',opt)


def both(t):
    E = []
    n = 4*(t+1)
    def add(u,v,c):
        E.append((u,v,c,c))
    for i in range(t+1):
        for a,b in combinations(range(4*i,4*i+4),2):
            add(a,b,0)
    for i,j in [(i,(i+1)%t) for i in range(t)]+[(0,t)]:
        a,b = 4*i,4*i+1
        x,y = 4*j,4*j+1
        add(a,x,0)
        add(a,y,1)
        add(b,x,1)
        add(b,n,1)
        add(n,n+1,0)
        add(n+1,y,1)
        n += 2
    def enum(V):
        if not V:
            yield set()
            return
        x = min(V,key=lambda u:len(adj[u]&V))
        for y in adj[x]&V:
            for F in enum(V-{x,y}):
                yield F|{idx[frozenset([x,y])]}
    idx = {frozenset(e[:2]):i for i,e in enumerate(E)}
    adj = {u:set() for u in range(n)}
    for u,v,_,_ in E:
        adj[u].add(v)
        adj[v].add(u)
    P = list(enum(set(range(n))))
    red = mask(i for i,e in enumerate(E) if e[2])
    costs = [(mask(F)&red).bit_count() for F in P]
    assert costs.count(0)==3**(t+1)
    assert sorted(c for c in costs if c%2)==[t]*(3*2**t)
    assert set.union(*(F for F,c in zip(P,costs) if c<=2))==set(range(len(E)))
    assert max(costs)==t+1
    A = P[costs.index(t+1)]
    for F,c in zip(P,costs):
        if t+1-c>2:
            assert not nx.is_connected(nx.Graph([E[i][:2] for i in A^F]))
        if c==0:
            mate = {a:b for i in F for a,b in (E[i][:2],E[i][:2][::-1])}
            D = nx.DiGraph((a,mate[b]) for i,e in enumerate(E) if i not in F and not e[2]
                           for a,b in (e[:2],e[:2][::-1]))
            assert nx.is_strongly_connected(D.subgraph(range(4*(t+1))))
    M = P[costs.index(0)]
    minimum = oracle(n,E,M)
    D = [mask(F)^mask(M) for F in P]
    assert minimum(red)[0]==1
    assert feasible(2,n,E,D,M,red,minimum) is None
    new = []
    for i,(a,b,_,_) in enumerate(E):
        pos = i-6*(t+1)
        w = int(pos>=0 and pos%6 in (0,1,2,3))
        new.append((a,b,w,w))
    assert all(sum(new[i][2] for i in F)==c for F,c in zip(P,costs))
    assert oracle(n,new,M)(mask(i for i,e in enumerate(new) if e[2]))[0]==t
    print('combined',t,len(P),'matchings, optimized bound 1')


if __name__=='__main__':
    for t in (3,5):
        both(t)
    for t in (3,5,7,9):
        for join in (True,False):
            audit(t,join)

