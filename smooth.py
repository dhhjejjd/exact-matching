"""Exact rational rounding and interval audit. Python 3.10+, standard library.
A flip input (gain, support) uses a set of matching-edge IDs for support.
The user of round_flips supplies valid alternating flips of a common matching.
"""
from collections import Counter
from fractions import Fraction as Q
from math import ceil,prod


def score(x):
    t = x % 1
    return 4*min(t,1-t)**2


def round_flips(L,H,backup,flips,y,b,groups=None):
    assert b>0 and 1<=H<L and len(y)==len(flips)
    assert all(1<=g<=H for g,S in backup+flips)
    assert all(y0>=0 for y0 in y)
    y = list(map(Q,y))
    owner = {}
    for j,(_,S) in enumerate(backup):
        for v in S:
            assert v not in owner
            owner[v] = j
    W = sum(g for g,S in backup)
    N = [{j for j,(_,T) in enumerate(flips) if S&T} for _,S in flips]
    assert all(i in D and sum(y[j] for j in D)<=1 for i,D in enumerate(N))
    hit = [{owner[v] for v in S if v in owner} for _,S in flips]
    c = [max(Q(g,2),sum(backup[j][0] for j in hit[i])-Q(g,2))
         for i,(g,S) in enumerate(flips)]
    J = [j for j in range(1,L) if 2*H*min(j,L-j)>=L]
    gains = {g for g,S in flips}
    if groups is None:
        groups = [[j] for j in J]
    assert sorted(j for group in groups for j in group)==J
    rows = [{g:min(score(Q(j*g,L)) for j in group) for g in gains}
            for group in groups]
    types = [(g,y[i]) for i,(g,S) in enumerate(flips)]
    M = max(1,ceil(sum(y)))
    C = sum(a*d for a,d in zip(y,c))
    free = set(range(len(flips)))
    counts = Counter(types)
    factors = [Q(len(group)) for group in groups]
    spent = Q(0)
    out = []

    def terms(r):
        remain = [{t:1-Q(r,3*M)*t[1]*row[t[0]] for t in counts}
                  for row in rows]
        values = [v*prod(tab[t]**k for t,k in counts.items())
                  for v,tab in zip(factors,remain)]
        return remain,values

    cur = sum(terms(M)[1])+C/b
    if cur>=1:
        raise ValueError("sufficient certificate not met")
    for r in range(M-1,-1,-1):
        remain,values = terms(r)
        opts = [(sum(values)+(spent+Q(r,M)*C)/b,None)]
        seen = set()
        for i in sorted(free):
            if not y[i]:
                continue
            g = flips[i][0]
            removed = Counter(types[j] for j in N[i]&free)
            key = g,c[i],frozenset(removed.items())
            if key in seen:
                continue
            seen.add(key)
            val = (spent+c[i]+Q(r,M)*C)/b
            for v,row,tab in zip(values,rows,remain):
                val += v*(1-row[g])/prod(tab[t]**k for t,k in removed.items())
            opts.append((val,i))
        new,i = min(opts,key=lambda x:x[0])
        assert new<=cur
        cur = new
        if i is not None:
            out.append(i)
            spent += c[i]
            factors = [v*(1-row[flips[i][0]]) for v,row in zip(factors,rows)]
            counts.subtract(types[j] for j in N[i]&free)
            free -= N[i]
    assert sum(factors)+spent/b<1
    deleted = set().union(*(hit[i] for i in out))
    pool = [flips[i] for i in out]+[F for j,F in enumerate(backup) if j not in deleted]
    assert sum(len(S) for g,S in pool)==len(set().union(*(S for g,S in pool)))
    assert sum(g for g,S in pool)<L
    return pool,out,spent,W


def audit():
    # Each module is a gain-2 swap and a gain-3 directed triangle
    # sharing one identity. They cannot both be selected.
    t = 1024
    L = 4*t+1
    backup = [(3,{4*i,4*i+2,4*i+3}) for i in range(t)]
    flips = backup+[(2,{4*i,4*i+1}) for i in range(t)]
    a = 192
    b = 7*a
    groups = [[],[]]
    for j in range(1,L):
        u = Q(min(j,L-j),L)
        if u>=Q(1,6):
            groups[int(u>=Q(2,5))].append(j)
    pool,out,spent,W = round_flips(L,3,backup,flips,[Q(a,t)]*(2*t),b,groups)
    # Recover every guaranteed weight by independent subset sums.
    parent = {0:None}
    for i,(g,S) in enumerate(pool):
        for w in list(parent):
            parent.setdefault(w+g,(w,i))
    T = sum(flips[i][0] for i in out)
    lo = max(0,(T-3+1)//2)
    hi = min(T,(T+3)//2)+sum(g for g,S in pool[len(out):])
    assert lo<=b and hi>=W-b
    for k in range(lo,hi+1):
        w = k
        used = set()
        while w:
            w,i = parent[w]
            assert not used & pool[i][1]
            used.update(pool[i][1])
    print('selected',Counter(flips[i][0] for i in out),'penalty',spent)
    print('witnesses checked',lo,hi,'pool size',len(pool))


if __name__=='__main__':
    audit()

