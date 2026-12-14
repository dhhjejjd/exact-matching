"""Cheapest two distinct sums, modulo m, on a BvN graph. NetworkX 3.x.
Edges are tuples (u,v,cost,label) with integer vertices. Return edge indices.
A group of arbitrary rank is treated in the note; code uses cyclic groups.
"""
from collections import Counter
from itertools import combinations
from random import Random
import networkx as nx


class Obstruction(Exception):
    """The sufficient certificate failed. Never interpret as infeasibility."""


def keep(table,key,item):
    if key not in table or item[0]<table[key][0]:
        table[key] = item
        if len(table)>2:
            del table[max(table,key=lambda t:table[t][0])]


def simple_parts(path,arcs):
    stack = [arcs[path[0]][0]]
    edges = []
    for a in path:
        u,v,_,_,_,_ = arcs[a]
        assert stack[-1]==u
        edges.append(a)
        if v in stack:
            i = stack.index(v)
            yield edges[i:]
            stack,edges = stack[:i+1],edges[:i]
        else:
            stack.append(v)
    assert not edges


def split(n,E,M,C,arcs):
    counts = Counter({i:2 for i in M})
    for a in C:
        i,j = arcs[a][4:]
        counts[i] += 1
        counts[j] -= 1
    adj = [[] for _ in range(n)]
    for i,num in counts.items():
        assert num>=0
        for _ in range(num):
            for u in E[i][:2]:
                adj[u].append(i)
    assert all(len(row)==2 for row in adj)
    halves = [set(),set()]
    for s in range(n):
        v,side = s,0
        while adj[v]:
            i = adj[v].pop()
            u,w = E[i][:2]
            v = u+w-v
            adj[v].remove(i)
            halves[side].add(i)
            side ^= 1
        if side:
            raise Obstruction('odd component',C,counts)
    return halves


def best(n,E,m):
    """Return [] or [minimum] or [minimum, cheapest different sum]."""
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for i,(u,v,c,z) in enumerate(E):
        if not G.has_edge(u,v) or G[u][v]['weight']>c:
            G.add_edge(u,v,weight=c,index=i)
    M = {G[u][v]['index'] for u,v in nx.min_weight_matching(G)}
    if 2*len(M)!=n:
        return []
    fixed = {v:i for i in M for v in E[i][:2]}
    arcs = []
    out = [[] for _ in range(n)]
    for i,(u,v,c,z) in enumerate(E):
        if i in M:
            continue
        for a,b in ((u,v),(v,u)):
            j = fixed[b]
            x,y,d,r = E[j]
            out[a].append(len(arcs))
            arcs.append((a,x+y-b,c-d,(z-r)%m,i,j))
    opt = None
    for s in range(n):
        dp = {s:{0:(0,())}}
        for _ in range(n):
            nxt = {}
            for u,T in dp.items():
                for a in out[u]:
                    _,v,c,z,_,_ = arcs[a]
                    for r,(d,path) in T.items():
                        keep(nxt.setdefault(v,{}),(z+r)%m,(d+c,path+(a,)))
            dp = nxt
            if not dp:
                break
            for r,(d,path) in dp.get(s,{}).items():
                if d<0:
                    raise Obstruction('negative closed walk',path)
                if r and (opt is None or d<opt[0]):
                    opt = d,path
    if opt is None:
        return [M]
    C = next(C for C in simple_parts(opt[1],arcs) if sum(arcs[a][3] for a in C)%m)
    halves = split(n,E,M,C,arcs)
    change = lambda F: sum(E[i][3] for i in F)%m
    cost = lambda F:sum(E[i][2] for i in F)
    Y = min((F for F in halves if change(F)!=change(M)),key=cost)
    assert cost(Y)==cost(M)+opt[0]
    return [M,Y]


def all_pm(V,E):
    if not V:
        yield set()
        return
    s = min(V)
    for i,(a,b,_,_) in enumerate(E):
        if s in (a,b) and a in V and b in V:
            for F in all_pm(V-{a,b},E):
                yield F|{i}


def prism(t):
    # Rungs 03 and 14 expanded into paths with odd-position cost t.
    E = [(a,b,int((a,b)==(0,2)),int((a,b)==(0,2)))
         for a,b in [(0,1),(0,2),(1,2),(3,4),(3,5),(4,5),(2,5)]]
    n = 6
    for a,b in [(0,3),(1,4)]:
        P = [a,*range(n,n+2*t-2),b]
        n += 2*t-2
        E.extend((x,y,1-i%2,1-i%2) for i,(x,y) in enumerate(zip(P,P[1:])))
    return n,E


def contract(n,E,m,S):
    """One supplied tight shore, both quotient graphs promised BvN."""
    def sub(V):
        ids = {u:j for j,u in enumerate(sorted(V))}
        I = [i for i,(u,v,c,z) in enumerate(E) if u in V and v in V]
        return I,[(ids[E[i][0]],ids[E[i][1]],*E[i][2:]) for i in I]
    T = set(range(n))-S
    back,Q = sub(T)
    records = [{i} for i in back]
    mark = len(T)
    names = {v:i for i,v in enumerate(sorted(T))}
    for i,(x,y,c,z) in enumerate(E):
        if (x in S)==(y in S):
            continue
        a,b = (x,y) if x in S else (y,x)
        I,R = sub(S-{a})
        for F in best(len(S)-1,R,m):
            bundle = {I[j] for j in F}|{i}
            records.append(bundle)
            Q.append((mark,names[b],sum(E[j][2] for j in bundle),
                      sum(E[j][3] for j in bundle)%m))
    return [set().union(*(records[i] for i in M)) for M in best(len(T)+1,Q,m)]


def test():
    rng = Random(771)
    checks = 0
    for n in (4,6,8,10):
        # Odd wheel, balanced bipartite, and parallel variants.
        for G in (nx.wheel_graph(n),nx.complete_bipartite_graph(n//2,n//2)):
            for m in (2,3,5,2**127-1):
                for trial in range(12):
                    E = [(a,b,rng.randint(-9,9),rng.randrange(m)) for a,b in G.edges
                         for _ in range(1+int(trial%3==0 and rng.random()<0.3))]
                    res = best(n,E,m)
                    P = list(all_pm(set(range(n)),E))
                    def cost(F):return sum(E[i][2] for i in F)
                    def z(F):return sum(E[i][3] for i in F)%m
                    assert all(F in P for F in res) and cost(res[0])==min(map(cost,P))
                    diff = [F for F in P if z(F)!=z(res[0])]
                    assert len(res)==1+bool(diff)
                    if diff:
                        assert z(res[1])!=z(res[0]) and cost(res[1])==min(map(cost,diff))
                    checks += 1
    print('brute-force comparisons',checks)
    # Replace one row of K3,3 by a triangle. Every matching uses one exit.
    graph = [(0,1),(1,2),(0,2)]+[(u,v) for u in range(5) for v in (5,6,7)]
    for m in (2,4,11):
        for _ in range(30):
            E = [(u,v,rng.randint(-9,9),rng.randrange(m)) for u,v in graph]
            P = list(all_pm(set(range(8)),E))
            res = contract(8,E,m,{0,1,2})
            assert all(F in P for F in res)
            for bad in {z(F) for F in P}|{0}:
                def avoiding(L):
                    return min((cost(F) for F in L if z(F)!=bad),default=None)
                assert avoiding(res)==avoiding(P)
    print('90 tight-cut comparisons OK')
    for t in (3,5,9,17):
        n,E = prism(t)
        vals = sorted(sum(E[i][2] for i in F) for F in all_pm(set(range(n)),E))
        assert vals==[0,t,t+1,2*t]
        try:
            best(n,E,2)
        except Obstruction as ex:
            assert ex.args[0]=='odd component'
            assert sum(E[i][2]*r for i,r in ex.args[2].items())==1
        else:
            raise AssertionError('expected unsplittable relaxation')
    print('prism obstructions OK')


if __name__=='__main__':
    test()

