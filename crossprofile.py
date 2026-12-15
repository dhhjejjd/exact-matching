"""Exact two-sided endpoint profiles. Needs budgetprofile.py, NetworkX 3.x
and SymPy. Explicit lists give the pattern bound in crossprofile.md.
"""
from itertools import combinations, product
from random import Random
from collections import Counter

from budgetprofile import cheapest, direct, profile, system


class Found(Exception):
    pass


def interval(G,I,y):
    if sum(y)>G[0]:
        return None
    lo = cheapest(G,I,y)
    if lo is None:
        return None
    hi = cheapest(G,I,y,maximum=True)
    assert hi is not None
    return lo,hi


def solve(G,k,tree=None,*,stats=None):
    """A leaf is an int, a join is a pair. With no tree try free steps."""
    p = len(G[2])
    stats = Counter() if stats is None else stats

    def test(I,y):
        stats['probes'] += 1
        ends = interval(G,I,y)
        if ends is None:
            return False
        lo,hi = ends
        a,b = (sum(profile(M,p))//2 for M in ends)
        if a==k:
            raise Found(lo)
        if b==k:
            raise Found(hi)
        return a<k<b

    def merge(A,B):
        I,L = A
        J,R = B
        K = I+J
        rows = [x+y for x in L for y in R if test(K,x+y)]
        stats['max_list'] = max(stats['max_list'],len(rows))
        return K,rows

    def raw(i):
        return [i],[(x,) for x in range(len(G[2][i])+1)]

    def visit(t):
        if isinstance(t,int):
            return merge(([],[()]),raw(t))
        a,b = t
        left = visit(a)
        if not left[1]:
            return left
        return merge(left,visit(b))

    def greedy():
        state = ([],[()])
        todo = list(range(p))
        while todo and state[1]:
            best = None
            for j in todo:
                K,rows = merge(state,raw(j))
                rank = system(rows,len(K)).rank()
                if not rows or rank==system([x[:-1] for x in rows],len(K)-1).rank():
                    chosen = j,(K,rows)
                    break
                if best is None or len(rows)<best[0]:
                    best = len(rows),j,(K,rows)
            else:
                stats['paid'] += 1
                chosen = best[1:]
            j,state = chosen
            todo.remove(j)
        return state

    def leaves(t):
        if isinstance(t,int):
            return [t]
        return leaves(t[0])+leaves(t[1])
    if tree is not None and sorted(leaves(tree))!=list(range(p)):
        raise ValueError('supply each type exactly once')
    try:
        if not test([],()):
            return None
        I,live = visit(tree) if tree is not None else greedy()
        assert not live
        return None
    except Found as ans:
        return ans.args[0]


def balanced(order):
    if len(order)<2:
        return order[0] if order else None
    h = len(order)//2
    return balanced(order[:h]),balanced(order[h:])


def chain_counts(m,s):
    """Enumerate the proved chain count model, not graph matchings."""
    short = [2+j%2 for j in range(m)]
    S = sum(short)
    H = (s-1)*S+1
    D = (s-2)*m*H-s*S+4
    r = (s+1)//2
    k = r*D+m*H+s*S-2
    assert 4*k==2*s*(D+m*H+S)
    assert 2*D>(s-1)*m*H+2 and 2*D>(s-1)*S-2
    low,high = [],[]
    totals = set()
    for v in product(range(1,s+1,2),repeat=2*m+1):
        cost = D*v[0]+H*sum(v[1:m+1])+sum(b*u for b,u in zip(short,v[m+1:]))
        totals.add(cost)
        (low if cost<k else high).append(v)
    assert k not in totals and {k-2,k+2}<=totals
    width = 2*m+1
    for R,guard in [(low,1),(high,s)]:
        base = next(x for x in R if x[0]==guard)
        # Full rank from one guard layer plus a point in a different layer.
        basis = [base]
        for j in range(1,width):
            basis.append(next(x for x in R if x[j]!=base[j] and
                         all(x[i]==base[i] for i in range(width) if i!=j)))
        basis.append(next(x for x in R if x[0]!=base[0]))
        assert system(basis,width).rank()==2*m+1

    def common(I):
        def project(R):
            return {tuple(x[i] for i in I) for x in R}
        return project(low)&project(high)
    order = list(range(width))
    assert all(len(common(order[:j]))==1 for j in range(len(order)))
    assert not common(order)
    # Repeated copies of the same chain coordinate do not change equality.
    assert all(common(I) for I in combinations(range(width),2*m))
    assert len(common(range(1,width)))==((s+1)//2)**(2*m)
    print('chain model',m,s,'half target',k,'smallest empty projection',width)


def test():
    rng = Random(741)
    totals = Counter()
    def check(G):
        n,B,S,J = G
        p = len(S)
        Y = {profile(M,p) for M in direct(G)}
        order = list(range(p))
        rng.shuffle(order)
        for i in range(p+1):
            I = order[:i]
            vals = {tuple(y[j] for j in I) for y in Y}
            y = (rng.choice(sorted(vals)) if vals and rng.randrange(2)
                 else tuple(rng.randint(0,len(S[j])) for j in I))
            a = [sum(q) for q in Y if tuple(q[j] for j in I)==y]
            ends = interval(G,I,y)
            assert bool(a)==(ends is not None)
            if a:
                assert [sum(profile(M,p)) for M in ends]==[min(a),max(a)]
            totals['intervals'] += 1
        for k in range(n//2+1):
            for tree in [None,balanced(order)]:
                M = solve(G,k,tree)
                assert (M is not None)==any(sum(q)==2*k for q in Y)
                if M is not None:
                    assert profile(M,p) in Y and sum(profile(M,p))==2*k
                totals['calls'] += 1

    check((4,{(0,1),(2,3)},[{0,1,2},{0,2,3}],{(0,0),(0,1),(1,1)}))
    for _ in range(120):
        n = rng.choice([2,4,6,8])
        p = rng.randrange(6)
        S = [{v for v in range(n) if rng.randrange(4)==0} or {rng.randrange(n)}
             for i in range(p)]
        B = {e for e in combinations(range(n),2) if rng.randrange(3)==0}
        J = {(i,j) for i in range(p) for j in range(i,p) if rng.randrange(2)}
        check((n,B,S,J))
    print('121 graphs',dict(totals))
    for m,s in [(2,5),(3,5),(4,5),(2,9)]:
        chain_counts(m,s)


if __name__=='__main__':
    test()

