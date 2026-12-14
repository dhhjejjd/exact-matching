"""Budgeted label avoidance on a leaf tree. Python 3.10+, NetworkX 3.x.
Place double.py beside this file. Vertices 0..n-1, cyclic labels.
A rooted tree is an integer leaf or a tuple of child trees.
"""
from collections import Counter
from itertools import combinations, product
from random import Random
import networkx as nx
from double import best, all_pm

EMPTY = frozenset()


def profiles(n,E,B,dirs):
    """Yield (profile,heavy directions) by disjoint feasible branches."""
    cuts = [frozenset(i for i,(a,b,*_) in enumerate(E) if (a in S)!=(b in S))
            for S in dirs]
    big = 1+2*sum(abs(c) for a,b,c,z in E)

    def feasible(yes,no,light):
        if yes & no:
            return False
        used = {v for i in yes for v in E[i][:2]}
        if len(used)!=2*len(yes):
            return False
        G = nx.Graph()
        G.add_nodes_from(set(range(n))-used)
        hits = Counter(i for j in light for i in cuts[j])
        for i,(a,b,c,z) in enumerate(E):
            if i in no or a in used or b in used:
                continue
            w = c+big*hits[i]
            if not G.has_edge(a,b) or G[a][b]['weight']>w:
                G.add_edge(a,b,weight=w,index=i)
        F = yes | {G[a][b]['index'] for a,b in nx.min_weight_matching(G)}
        return (2*len(F)==n and all(len(F&cuts[j])<=1 for j in light)
                and sum(E[i][2] for i in F)<=B)

    def visit(j,yes,no,light,pending):
        if not feasible(yes,no,light):
            return
        if pending:
            i = min(pending)
            rest = pending-{i}
            yield from visit(j,yes|{i},no,light,rest)
            yield from visit(j,yes,no|{i},light,rest)
        elif j==len(cuts):
            yield yes,frozenset(range(j))-light
        else:
            C = cuts[j]
            if len(C&yes)<=1:
                yield from visit(j+1,yes,no,light|{j},EMPTY)
            for a,b in combinations(sorted(C-no),2):
                fixed = yes|{a,b}
                banned = no|{i for i in C if i<b and i!=a}
                if not fixed & banned:
                    yield from visit(j+1,fixed,banned,light,C-fixed-banned)
    yield from visit(0,EMPTY,EMPTY,EMPTY,EMPTY)


def route(n,E,B,p,tree,exact=False):
    """Return up to two affordable witnesses of distinct sums and statistics.
    With exact=True use binary trees and return one witness per affordable cost."""
    cost = lambda F:sum(E[i][2] for i in F)
    label = lambda F:sum(E[i][3] for i in F)%p
    stats = Counter()
    def keep(seq):
        if exact:
            return list({cost(F):F for F in seq}.values())
        out = []
        for F in sorted(seq,key=cost):
            if all(label(F)!=label(X) for X in out):
                out.append(F)
                if len(out)==2:
                    break
        return out

    def merge(A,D):
        return keep(a|d for a in A for d in D)

    def visit(T):
        if isinstance(T,int):
            return {T},{frozenset([i]):[EMPTY] for i,e in enumerate(E) if T in e[:2]}
        if exact and len(T)!=2:
            raise ValueError("exact mode expects a binary tree")
        kids = [visit(t) for t in T]
        sets = [s for s,D in kids]
        tables = [D for s,D in kids]
        V = set.union(*sets)
        dirs = sets+[set(range(n))-V]
        parent = len(sets)
        node = {v:j for j,S in enumerate(dirs) for v in S}
        ends = {i:{node[a],node[b]} for i,(a,b,*_) in enumerate(E) if node[a]!=node[b]}
        ans = {}
        for H,heavy in profiles(n,E,B,dirs):
            stats['profiles']+=1
            fixed = {j:frozenset(i for i in H if j in ends[i]) for j in range(parent+1)}
            touched = {j for j,J in fixed.items() if J}
            active = {j for j,S in enumerate(dirs) if len(S)%2}-touched
            base = [H-fixed[parent]]
            for j in set(range(parent))-active:
                base = merge(base,tables[j].get(fixed[j],[]))
            if not base:
                continue
            opts = [None] if parent not in active else [
                i for i,L in ends.items() if parent in L and L<=active]
            for pin in opts:
                paid,rest,key = base,active,fixed[parent]
                if pin is not None:
                    key = frozenset([pin])
                    j, = ends[pin]-{parent}
                    paid = merge(paid,tables[j].get(key,[]))
                    rest = active-ends[pin]
                if not paid:
                    continue
                ids = {j:r for r,j in enumerate(sorted(rest))}
                Q,records = [],[]
                for i,L in ends.items():
                    if not L<=rest:
                        continue
                    a,b = sorted(L)
                    J = frozenset([i])
                    bundles = merge(tables[a].get(J,[]),tables[b].get(J,[]))
                    for F in bundles:
                        X = F|J
                        Q.append((ids[a],ids[b],cost(X),label(X)))
                        records.append(X)
                stats['largest'] = max(stats['largest'],len(rest))
                if exact and rest:
                    assert len(rest)==2
                    local = [{i} for i in range(len(Q))]
                else:
                    local = best(len(rest),Q,p) if rest else [set()]
                A = [EMPTY.union(*(records[i] for i in F)) for F in local]
                ans[key] = keep(ans.get(key,[])+merge(paid,A))
        return V,ans
    V,table = visit(tree)
    assert V==set(range(n))
    out = [F for F in table.get(EMPTY,[]) if cost(F)<=B]
    for F in out:
        assert sorted(x for i in F for x in E[i][:2])==list(range(n))
    return out,stats


def binary(V):
    if len(V)==1:
        return V[0]
    k = len(V)//2
    return binary(V[:k]),binary(V[k:])


def audit():
    rng = Random(337)
    for n in (4,6,8):
        for t in range(12):
            E = [(a,b,rng.randint(-4,5),rng.randrange(7))
                 for a,b in combinations(range(n),2)
                 for _ in range(rng.choice([0,1,1,1,2]))]
            cost = lambda F:sum(E[i][2] for i in F)
            label = lambda F:sum(E[i][3] for i in F)%7
            B = rng.randint(-6,5)
            eligible = [F for F in all_pm(set(range(n)),E) if cost(F)<=B]
            T = binary(list(range(n)))
            out,_ = route(n,E,B,7,T)
            exact,_ = route(n,E,B,7,T,exact=True)
            assert set(map(cost,exact))==set(map(cost,eligible))
            for z in range(7):
                opt = lambda A:min((cost(F) for F in A if label(F)!=z),default=None)
                assert opt(out)==opt(eligible)
            dirs = [set(range(0,n,3)),set(range(1,n,3)),set(range(2,n,3))]
            brute = set()
            for F in eligible:
                C = [{i for i in F if len(set(E[i][:2])&S)==1} for S in dirs]
                brute.add(EMPTY.union(*(X for X in C if len(X)>1)))
            H = [h for h,D in profiles(n,E,B,dirs)]
            assert set(H)==brute and len(H)==len(brute)
    print('signed costs, parallel edges, profile checks OK')


if __name__=='__main__':
    audit()

def ring(m,B):
    E = []
    for j in range(m):
        for a,b in nx.petersen_graph().edges:
            w = int((a,b) in {(0,1),(5,7),(6,9)})
            E.append((10*j+a,10*j+b,w,w))
        for a,b in product((0,1),(5,7)):
            E.append((10*j+a,10*((j+1)%m)+b,1,1))
    T = binary([binary(list(range(10*j,10*j+10))) for j in range(m)])
    A,stats = route(10*m,E,B,2,T,exact=B==7)
    weights = sorted(sum(E[i][2] for i in F) for F in A)
    assert weights==([0] if B==5 else [0,2,4,6,7])
    print('weights returned',weights)
    print('Petersen',m,B,stats,flush=True)


def triangles(t):
    E = [(a,b,0,0) for i in range(2*t) for a,b in combinations(range(3*i,3*i+3),2)]
    E += [(a,b,1,int((a,b)==(0,3*t))) for a,b in product(range(3*t),range(3*t,6*t))]
    T = tuple(binary(list(range(3*i,3*i+3))) for i in range(2*t))
    A,stats = route(6*t,E,t,2,T)
    assert len(A)==2 and stats['largest']==2*t
    print('triangles',t,stats,flush=True)


if __name__=='__main__':
    triangles(3)
    ring(6,5)
    ring(6,7)

