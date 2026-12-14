"""Minimum broken-block penalty. Requires double.py and NetworkX 3.x.
Input simple graph as (u,v,unused,label), cyclic group modulo m.
Blocks are lists of vertices in cyclic order, starting with an A-edge.
Caller promises a BvN refined quotient. No automatic promise check.
"""
from random import Random
import networkx as nx
from double import best, all_pm


def solve(E, blocks, p, m, expand=()):
    idx = {frozenset(e[:2]):i for i,e in enumerate(E)}
    assert len(idx)==len(E)
    own,port,pot = {},{},{}
    base = set()
    N = 0
    defaults = []
    for i,V in enumerate(blocks):
        assert len(V)%2==0
        t = 0
        for j,u in enumerate(V):
            assert u not in own
            own[u],port[u],pot[u] = i,N+(j if i in expand else j%2),t
            k = idx[frozenset((u,V[(j+1)%len(V)]))]
            base.add(k)
            t = (E[k][3]-t)%m
        assert t==0
        if i not in expand:
            defaults.append((N,N+1,0,0))
        N += len(V) if i in expand else 2
    links = []
    for k,(u,v,_,z) in enumerate(E):
        if k in base and own[u] not in expand:
            continue
        a,b = port[u],port[v]
        if a==b:
            raise ValueError("expand block with same-side chord")
        c = sum(p[i] for i in (own[u],own[v]) if i not in expand)
        links.append(((a,b,c,(z-pot[u]-pot[v])%m),k))
    ans = None
    for mask in range(1<<len(expand)):
        frozen = {i for j,i in enumerate(expand) if not mask>>j&1}
        Q,ids = defaults[:],[None]*len(defaults)
        for e,k in links:
            if k in base or all(own[u] not in frozen for u in E[k][:2]):
                Q.append(e)
                ids.append(k)
        for X in best(N,Q,m):
            if not sum(Q[k][3] for k in X)%m:
                continue
            Y = {ids[k] for k in X if ids[k] is not None}
            used = {u for k in Y for u in E[k][:2]}
            G = nx.Graph()
            G.add_nodes_from(set(own)-used)
            G.add_edges_from(E[k][:2] for k in sorted(base) if used.isdisjoint(E[k][:2]))
            Y.update(idx[frozenset(e)] for e in nx.max_weight_matching(G,maxcardinality=True))
            assert len(Y)*2==len(own)
            active = {own[u] for k in Y-base for u in E[k][:2]}
            val = sum(p[i] for i in active)
            assert sum(E[k][3] for k in Y)%m!=sum(pot.values())%m
            if ans is None or val<ans[0]:
                ans = val,Y
    return ans


def check(E,blocks,p,m,expand=()):
    V = set().union(*blocks)
    A = {frozenset(B[j:j+2]) for B in blocks for j in range(0,len(B),2)}
    zero = sum(z for u,v,_,z in E if frozenset((u,v)) in A)%m
    def penalty(Y):
        F = {frozenset(E[k][:2]) for k in Y}
        return sum(c for B,c in zip(blocks,p)
                   if not any(all(frozenset((B[j],B[(j+1)%len(B)])) in F
                                  for j in range(s,len(B),2)) for s in (0,1)))
    valid = [Y for Y in all_pm(V,E) if sum(E[k][3] for k in Y)%m!=zero]
    sol = solve(E,blocks,p,m,expand)
    if not valid:
        assert sol is None
        return None
    assert sol[1] in valid and sol[0]==penalty(sol[1])==min(map(penalty,valid))
    return sol[0]


if __name__=="__main__":
    r = Random(641)
    for trial in range(300):
        n = r.choice([8,10,12])
        m = r.randrange(2,10)
        t = [r.randrange(m) for _ in range(n)]
        blocks = []
        j = 0
        while j<n:
            l = 2*r.randint(1,min(4,(n-j)//2))
            blocks.append(list(range(j,j+l)))
            j += l
        base = {frozenset((u,v)) for B in blocks for u,v in zip(B,B[1:]+B[:1])}
        E = [(u,v,0,(t[u]+t[v])%m if frozenset((u,v)) in base else r.randrange(m))
             for u in range(0,n,2) for v in range(1,n,2)
             if frozenset((u,v)) in base or r.random()<.52]
        p = [r.randrange(6) for B in blocks]
        check(E,blocks,p,m)
        check(E,blocks,p,m,tuple(range(min(2,len(p)))))
    def ring(s):
        return [(s+i,s+(i+1)%4,0,i%2) for i in range(4)]
    L = list(range(4))
    E = ring(0)+ring(4)+[(u,v,0,0) for u,v in [(0,4),(1,4),(2,5),(3,5)]]
    assert check(E,[L,list(range(4,8))],[2,2],2)==4
    H = ring(0)+[(u,v,0,int(u==0)) for u,v in [(0,4),(4,5),(5,2),(1,6),(6,7),(7,3)]]
    assert check(H,[L,[4,5],[6,7]],[2,0,0],2,(0,))==2
    assert check(ring(0)+[(0,2,0,1),(1,3,0,0)],[L],[2],2,(0,))==2
    print("600 comparisons with enumeration and three nonbipartite examples passed")
