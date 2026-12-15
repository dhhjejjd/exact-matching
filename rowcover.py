"""Exact all-count dynamic program of rowcover.md. Python 3.10+, SymPy.
A layout is a vertex (int) or a pair of layouts. Edges are (u,v,0 or 1).
partition(S) gives disjoint row groups covering shore S. The checker
verifies the no-hole condition for their observed slot unions.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb
from random import Random

from sympy import Matrix


def recover(S,edges,b,t):
    """Return at most b groups at threshold b(t-1)+1, or None.
    Each envelope candidate uses t rows and fewer than t extra slots.
    """
    S = frozenset(S)
    rows = {u:set() for u in S}
    for a,v,c in edges:
        if a in S and v not in S:
            rows[a].add((v,c))
        if v in S and a not in S:
            rows[v].add((a,c))
    D = set.union(*rows.values())
    def passes(G,h):
        slots = set.union(*(rows[u] for u in G))
        return all(len(slots-set.union(*(rows[u] for u in R)))<h
                   for R in combinations(G,h))
    h = b*(t-1)+1
    if passes(S,h):
        return [S]
    small = [R for k in range(1,min(t,len(S)+1)) for R in combinations(S,k)]
    large = set()
    for R in combinations(S,t):
        base = set.union(*(rows[u] for u in R))
        for size in range(t):
            for extra in combinations(D-base,size):
                large.add(frozenset(base.union(extra)))
    for a in range(b+1):
        for fixed in combinations(small,a):
            used = set().union(*fixed)
            if len(used)!=sum(map(len,fixed)):
                continue
            if used==S:
                return list(fixed)
            for size in range(1,b-a+1):
                for guesses in combinations(large,size):
                    assigned = defaultdict(set)
                    for u in S-used:
                        g = min((J for J in guesses if rows[u]<=J),key=len,default=None)
                        if g is None:
                            break
                        assigned[g].add(u)
                    else:
                        if all(passes(G,h) for G in assigned.values()):
                            return list(fixed)+list(assigned.values())
    return None


def representative(rows,d):
    """Column pivots of the square-free feature Gram matrix."""
    if not d:
        return [0]
    if len(rows)==1 or d>=len(rows[0]):
        return list(range(len(rows)))
    value = [sum(comb(i,j) for j in range(min(d,i)+1))
             for i in range(len(rows[0])+1)]
    gram = Matrix([[value[len(x&y)] for x in rows] for y in rows])
    return gram.rref()[1]


def layout_solver(n,edges,tree,partition,t,stats=None,*,certificates=None):
    """An optional builder gives a row certificate enumerator for each cut.
    Its keys must preserve all requests as specified in halltree.md.
    """
    stats = Counter() if stats is None else stats
    assert t>=1
    V = frozenset(range(n))
    adj = [defaultdict(set) for _ in V]
    for u,v,c in edges:
        assert u in V and v in V and u!=v and c in (0,1)
        adj[u][v].add(c)
        adj[v][u].add(c)

    def groups(S):
        if certificates is not None:
            return [(S,certificates(S))]
        data = []
        for block in partition(S):
            G = frozenset(block)
            assert G and G<=S
            slots = {u:{(v,c) for v in adj[u] if v not in S for c in adj[u][v]}
                     for u in G}
            D = set.union(*slots.values())
            for R in combinations(G,t):
                if len(D-set.union(*(slots[u] for u in R)))>=t:
                    raise ValueError('empty rectangle violates the supplied bound')
            # Also exploit the easy bounded-missing-degree case.
            miss = Counter(v for u in G for v in D-slots[u])
            delta = max([len(D-slots[u]) for u in G]+list(miss.values()))
            data.append((G,delta))
        assert sum(len(G) for G,d in data)==len(S)==len(set.union(*(set(G) for G,d in data)))
        return data

    def shrink(table,blocks):
        if certificates is not None:
            seen = set()
            out = {}
            for (X,c),M in table.items():
                for keys in product(*(make(X&G) for G,make in blocks)):
                    if (c,keys) not in seen:
                        seen.add((c,keys))
                        out[X,c] = M
            stats['dropped'] += len(table)-len(out)
            return out
        # Two live lists lie in disjoint blocks, so encode by one union.
        buckets = defaultdict(dict)
        for (X,c),M in table.items():
            sizes = tuple(len(X&G) for G,delta in blocks)
            buckets[c,sizes][X] = M
        out = {}
        for (c,sizes),choices in buckets.items():
            degree = sum(0 if r>=2*delta else min(r,4 if t==2 else 5*t)
                         for r,(G,delta) in zip(sizes,blocks))
            rows = list(choices)
            pivots = representative(rows,degree)
            stats['dropped'] += len(rows)-len(pivots)
            if degree:
                stats['positive_degree_drops'] += len(rows)-len(pivots)
            for i in pivots:
                X = rows[i]
                out[X,c] = choices[X]
        return out

    def visit(node):
        if isinstance(node,int):
            S = frozenset([node])
            return S,groups(S),{(S,0):()}
        A,GA,left = visit(node[0])
        B,GB,right = visit(node[1])
        assert A.isdisjoint(B)
        S = A|B
        GS = groups(S)
        cap = n-len(S)
        candidates = {}
        for (U,a),P in left.items():
            for (W,b),Q in right.items():
                # X contains skipped U vertices and still available W.
                stage = {(W,a+b):P+Q}
                for j,u in enumerate(sorted(U)):
                    temp = {}
                    remaining = len(U)-j-1
                    for (X,c),M in stage.items():
                        if len(X&A)<cap and len(X)+1<=cap+remaining:
                            temp[X|{u},c] = M
                        if len(X)-1<=cap+remaining:
                            for v in X&B:
                                for z in adj[u].get(v,()):
                                    e = (min(u,v),max(u,v),z)
                                    temp[X-{v},c+z] = M+(e,)
                    stage = shrink(temp,GA+GB)
                candidates.update({key:M for key,M in stage.items() if len(key[0])<=cap})
        return S,GS,shrink(candidates,GS)

    S,_,table = visit(tree)
    assert S==V
    return {c:M for (X,c),M in table.items() if not X}


def balanced(order):
    if len(order)==1:
        return order[0]
    mid = len(order)//2
    return balanced(order[:mid]),balanced(order[mid:])


def direct(n,E):
    @lru_cache(None)
    def counts(S):
        if not S:
            return {0}
        v = min(S)
        return {c+r for a,b,c in E if v in (a,b) and a in S and b in S
                for r in counts(S-{a,b})}
    return counts(frozenset(range(n)))


def test():
    rng = Random(99273)
    stats = Counter()
    count = 0
    def check(n,E,tree,partition,t,expected=None):
        nonlocal count
        ans = layout_solver(n,E,tree,partition,t,stats)
        assert set(ans)==(direct(n,E) if expected is None else expected)
        for c,M in ans.items():
            assert set(M)<=E and sum(z for u,v,z in M)==c
            assert sorted(v for u,w,z in M for v in (u,w))==list(range(n))
        count += 1

    # Unrestricted small inputs: group by exact row equality.
    for _ in range(65):
        n = rng.choice([4,6,8,10])
        E = {(i,j,z) for i,j in combinations(range(n),2) for z in (0,1)
             if rng.randrange(4)==0}
        def twins(S):
            classes = defaultdict(set)
            for u in S:
                key = frozenset((i+j-u,z) for i,j,z in E if u in (i,j) and i+j-u not in S)
                classes[key].add(u)
            return classes.values()
        check(n,E,balanced(rng.sample(range(n),n)),twins,1)

    # Two color classes, with a matching of missing edges.
    for _ in range(36):
        n = rng.choice([6,8,10])
        order = rng.sample(range(n),n)
        holes = {tuple(sorted(order[i:i+2])) for i in range(0,n,2)}
        E = {(u,v,int(u%2!=v%2)) for u,v in combinations(range(n),2) if (u,v) not in holes}
        def sides(S):
            return [G for i in (0,1) if (G:={v for v in S if v%2==i})]
        tree = balanced(rng.sample(range(n),n))
        check(n,E,tree,sides,2)
        if _<8:
            check(n,E,tree,lambda S:recover(S,E,2,2),3)
    # Many different exposures across a cut with one missing slot per row.
    n = 16
    E = {(i,j,0) for i,j in combinations(range(n),2) if j!=i+8}
    check(n,E,balanced(list(range(n))),lambda S:[S],2)
    # The incidence holes of the order-three affine plane contain no K2,2.
    # Add a universal point and a vertex with no cross edges.
    n = 20
    E = {(i,j,int(i<11<=j)) for i,j in combinations(range(n),2)
         if not (i<11<=j and (i==10 or
                 (i<9 and (i%3-((j-11)//3)*(i//3)-(j-11)%3)%3==0)))}
    def halves(S):
        return [G for a,b in [(0,10),(10,11),(11,20)] if (G:=S & set(range(a,b)))]
    old = stats['positive_degree_drops']
    check(n,E,(balanced(list(range(11))),balanced(list(range(11,20)))),halves,2)
    assert stats['positive_degree_drops']>old
    # Exercise nonconstant Gram compression independently on slice monomials.
    R = [frozenset(x) for x in combinations(range(8),4)]
    for d in (1,2,3):
        ids = representative(R,d)
        assert len(ids)==comb(8,d)
        for K in combinations(range(8),d):
            for mask in range(1<<d):
                assert any(all((v in R[i])==bool(mask>>j&1) for j,v in enumerate(K))
                           for i in ids)
    print(count,'exact spectrum and witness checks',dict(stats))
    assert stats['dropped']
    print('Gram checks on 70 sets passed')


if __name__=='__main__':
    test()

