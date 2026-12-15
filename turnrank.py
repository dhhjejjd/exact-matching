"""Budgeted avoidance by conflict branching. NetworkX 3, simple graphs.
Cost and cyclic label follow each endpoint pair. Returns original edge IDs.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from random import Random

from oddhit import minimum, UNKNOWN
from double import all_pm, keep
from double import Obstruction, simple_parts, split
import networkx as nx


def avoid(n,E,m,b,B,stats=None,*,coordinator=None):
    """Optional coordinator receives M and a cell oracle returning a
    matching, None, or a tuple of two conflicting edge indices.
    """
    assert len({tuple(sorted(e[:2])) for e in E})==len(E)
    assert all(0<=u<n and 0<=v<n and u!=v for u,v,_,_ in E)
    assert m>=1
    b %= m
    stats = Counter() if stats is None else stats
    cost = lambda P: sum(E[i][2] for i in P)
    label = lambda P: sum(E[i][3] for i in P)%m
    M = minimum(n,E)
    if M is None or cost(M)>B:
        return None
    if label(M)!=b:
        return M
    a = cost(M)
    fixed = {v:i for i in M for v in E[i][:2]}
    out = [[] for _ in range(n)]
    arcs = []
    for i,(u,v,c,z) in enumerate(E):
        if i not in M:
            for s,t in ((u,v),(v,u)):
                j = fixed[t]
                x,y,d,r = E[j]
                out[s].append(len(arcs))
                arcs.append((s,x+y-t,c-d,(z-r)%m,i,j))

    def walk(yes,no):
        @lru_cache(None)
        def possible(extra):
            I = yes|extra
            V = {v for i in I for v in E[i][:2]}
            if len(V)!=2*len(I) or I&no:
                return False
            pos = {v:j for j,v in enumerate(sorted(set(range(n))-V))}
            G = [(pos[u],pos[v],c,z) for i,(u,v,c,z) in enumerate(E)
                 if i not in no and u in pos and v in pos]
            T = minimum(len(pos),G)
            return T is not None and cost(I)+sum(G[i][2] for i in T)<=B

        if not possible(frozenset()):
            return None
        opt = None
        for start,(s,v,c,z,root,_) in enumerate(arcs):
            if not possible(frozenset([root])):
                continue
            dp = {(v,root):{z:(c,(start,))}}
            for length in range(1,n//2+1):
                nxt = {}
                for (u,last),table in dp.items():
                    for r,(d,path) in table.items():
                        if u==s and r and d<=B-a and (opt is None or d<opt[0]):
                            opt = d,path
                    if length==n//2:
                        continue
                    for j in out[u]:
                        _,w,h,q,i,_ = arcs[j]
                        if not possible(frozenset([root,last,i])):
                            continue
                        for r,(d,path) in table.items():
                            keep(nxt.setdefault((w,i),{}),(r+q)%m,(d+h,path+(j,)))
                dp = nxt
                if not dp:
                    break
        return opt

    def cell(yes,no):
        stats['nodes'] += 1
        opt = walk(yes,no)
        if opt is None:
            return None
        d,path = opt
        parts = list(simple_parts(path,arcs))
        delta = lambda C: sum(arcs[j][2] for j in C)
        C = min(parts,key=delta)
        if delta(C)>=0:
            C = next(P for P in parts if sum(arcs[j][3] for j in P)%m)
            assert delta(C)<=d
        try:
            halves = split(n,E,M,C,arcs)
        except Obstruction as ex:
            counts = ex.args[2]
            F = nx.Graph()
            for i,h in counts.items():
                if h:
                    F.add_edge(*E[i][:2],index=i)
            odd = next(V for V in nx.connected_components(F) if len(V)%2)
            v = next(u for u in sorted(odd) if counts[fixed[u]]==0)
            conflict = sorted(F[v][w]['index'] for w in F[v])
            assert len(conflict)==2
            assert any(arcs[j][0]==v for j in C)
            assert any(arcs[j][5]==fixed[v] and arcs[j][1]!=v for j in C)
        else:
            assert delta(C)>=0
            Y = min((P for P in halves if label(P)!=b),key=cost)
            assert len(Y)==n//2 and len({v for i in Y for v in E[i][:2]})==n
            assert label(Y)!=b and cost(Y)<=a+d<=B
            stats['off_branch'] += int(bool(Y&no) or not yes<=Y)
            return Y
        stats['negative'] += int(delta(C)<0)
        return tuple(conflict)

    if coordinator is not None:
        return coordinator(M,cell)

    def search(yes,no,depth):
        conflict = cell(yes,no)
        if not isinstance(conflict,tuple):
            return conflict
        if depth==0:
            return UNKNOWN
        for i in conflict:
            left = search(yes|{i},no,depth-1)
            if left is UNKNOWN:
                continue
            right = search(yes,no|{i},depth-1)
            if right is not UNKNOWN:
                return min((P for P in [left,right] if P is not None),
                           key=cost,default=None)
        return UNKNOWN

    for k in range(len(E)+1):
        Y = search(set(),set(),k)
        if Y is not UNKNOWN:
            stats['depth'] = k
            return Y
    raise AssertionError('depth exhausted')


def rings(sign):
    # Two pentagons with rungs and one padding pair.
    E = [(u+i,u+(i+1)%5,sign*int(i==0 and u==0),int(i==0 and u==0))
         for u in (0,5) for i in range(5)]
    E.extend((i,i+5,10*int(i!=0),0) for i in range(5))
    return E+[(10,11,0,0)]


if __name__=='__main__':
    hist = Counter()
    total = Counter()
    def check(n,E,m,b,B):
        valid = [F for F in all_pm(set(range(n)),E)
                 if sum(E[i][3] for i in F)%m!=b and sum(E[i][2] for i in F)<=B]
        stats = Counter()
        Y = avoid(n,E,m,b,B,stats)
        if not valid:
            assert Y is None
        else:
            c = lambda F:sum(E[i][2] for i in F)
            assert Y in valid and c(Y)==min(map(c,valid))
        hist[stats['depth']] += 1
        total.update(stats)
        return stats

    for sign in (-1,1):
        for t in (1,2,3):
            E = [(u+12*j,v+12*j,c,z) for j in range(t) for u,v,c,z in rings(sign)]
            check(12*t,E,2,0,11)
    square = [(12,13,0,0),(14,15,0,0),(12,14,1,1),(13,15,1,0)]
    assert check(16,rings(1)+square,2,0,13)['off_branch']
    for n in (6,12):
        E = [(i,j,int(i//2!=j//2),int(i==0 and j==2)) for i,j in combinations(range(n),2)]
        assert check(n,E,2,0,3)['depth']==0
    rng = Random(10019)
    for _ in range(250):
        n = rng.choice([4,6,8,10])
        m = rng.choice([2,3,6,2**89-1])
        E = [(i,j,rng.randint(-4,6),rng.randrange(m)) for i,j in combinations(range(n),2)
             if rng.randrange(3)]
        M = minimum(n,E)
        b = 0 if M is None else sum(E[i][3] for i in M)%m
        check(n,E,m,b,rng.randrange(-3,13))
    print('comparisons by depth',dict(hist),'negative conflicts',total['negative'],
          'off-branch returns',total['off_branch'])
    assert hist[1] and total['negative']

