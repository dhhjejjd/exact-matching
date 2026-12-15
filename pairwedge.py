"""Paired rank with few dense pairs. Same lists as torickernel.py.
Python 3.10+, standard library for rank. Tests also use
torickernel.py and its dependencies.
"""
from itertools import combinations,product
from collections import Counter


def addexp(a,b):
    return tuple(x+y for x,y in zip(a,b))


def sparse(n,small):
    # Each column value is zero or sign * X^exp times a component scalar.
    graph = [[] for _ in range(n)]
    pinned = set()
    dim = sum(map(len,small))
    offset = 0
    for group in small:
        for side in (0,1):
            row = [(pair[side],offset+i) for i,pair in enumerate(group)
                   if pair[side] is not None]
            if len(row)==1:
                pinned.add(row[0][0])
            if len(row)==2:
                for (a,i),(b,j) in (row,row[::-1]):
                    graph[a].append((b,i,j))
        offset += len(group)
    seen = {}
    free = {}
    count = 0
    for root in range(n):
        if root in seen:
            continue
        queue = [root]
        seen[root] = (1,(0,)*dim)
        ok = True
        for a in queue:
            if a in pinned:
                ok = False
            sign,w = seen[a]
            for b,i,j in graph[a]:
                t = list(w)
                t[i] += 1
                t[j] -= 1
                value = (-sign,tuple(t))
                if b not in seen:
                    seen[b] = value
                    queue.append(b)
                elif seen[b]!=value:
                    ok = False
        if ok:
            for a in queue:
                free[a] = (count+1,*seen[a])
            count += 1
    return count,free,(0,)*dim


def wedge(A,B):
    C = Counter()
    for (i,u),x in A.items():
        for (j,v),y in B.items():
            if i&j:
                continue
            parity = sum((i>>(b+1)).bit_count() for b in range(j.bit_length()) if j>>b&1)
            C[i|j,addexp(u,v)] += (-1)**parity*x*y
    return {k:v for k,v in C.items() if v}


def basis(vectors,zero):
    # Wedge the coordinate vectors in a NEW exterior algebra.
    # Map each coordinate (formerly a bit mask) to its own basis element.
    ids = {}
    volume = {(0,zero):1}
    for v in vectors:
        lifted = {(1<<ids.setdefault(j,len(ids)),u):a for (j,u),a in v.items()}
        trial = wedge(volume,lifted)
        if trial:
            volume = trial
            yield v


def coefficients(group,free,width,degree):
    sides = []
    for side in (0,1):
        row = {}
        for i,pair in enumerate(group):
            if pair[side] not in free:
                continue
            t,s,w = free[pair[side]]
            row[i] = ({(1<<j,w):s*t**j for j in range(width)}
                      if width else {(1<<(t-1),w):s})
        sides.append(row)
        if degree==1:
            yield from row.values()
    if degree==2:
        L,H = sides
        for i,j in product(L,H):
            if j<i and j in L and i in H:
                continue
            v = Counter(wedge(L[i],H[j]))
            if i!=j and j in L and i in H:
                v.update(wedge(L[j],H[i]))
            yield {k:a for k,a in v.items() if a}


def rank(n,pairs):
    """FPT in number of pairs having at least one row with >2 terms."""
    small,large = [],[]
    for group in pairs:
        size = max(sum(pair[h] is not None for pair in group) for h in (0,1))
        (small if size<=2 else large).append(group)
    c,free,zero = sparse(n,small)
    if not large or not c:
        return n-c
    width = 4*len(large) if c>4*len(large) else 0
    options = []
    for group in large:
        choices = [(0,{(0,zero):1})]
        for d in (1,2):
            choices.extend((d,v) for v in basis(coefficients(group,free,width,d),zero))
        options.append(choices)
    best = 0
    for sequence in product(*options):
        d = sum(t for t,_ in sequence)
        if d<=best or d>c:
            continue
        v = {(0,zero):1}
        for _,w in sequence:
            v = wedge(v,w)
            if not v:
                break
        if v:
            best = d
    return n-c+best


def shared_rank(n,pairs):
    """First peel all variables occurring only once."""
    from slotforest import intersection
    base = [[] for _ in pairs]
    tokens = {(j,False,j) for j in range(n)}
    for i,group in enumerate(pairs):
        for a,b in group:
            if a is not None and b is not None:
                base[i].append((a,b))
            elif a is not None:
                tokens.add((a,True,2*i))
            elif b is not None:
                tokens.add((b,True,2*i+1))

    def independent(X):
        units = {i for _,unit,i in X if unit}
        cols = {i for _,unit,i in X if not unit}
        if len(units)+len(cols)!=len(X):
            return False
        pos = {v:j for j,v in enumerate(sorted(cols))}
        restricted = [[(None if 2*i in units else pos.get(a),
                        None if 2*i+1 in units else pos.get(b))
                       for a,b in group] for i,group in enumerate(base)]
        return rank(len(cols),restricted)==len(cols)
    return intersection(tokens,independent)


def hexagons(G):
    # Cubic graph. Choose a different incident middle edge at each vertex.
    import networkx as nx
    B = nx.Graph()
    m = G.number_of_edges()
    Q = 4*m**3+1
    raw = [j+Q*j*j+Q*Q*j**3 for j in range(1,m+1)]
    labels = [5*max(raw)+x for x in raw]
    for (v,w),t in zip(G.edges(),labels):
        B.add_edge((0,v),(1,t))
        B.add_edge((0,w),(1,t))
    M = nx.bipartite.maximum_matching(B,top_nodes={(0,v) for v in G})
    gaps = set()
    slots = {0}
    lists = []
    for v in G:
        b = M[0,v][1]
        a,c = sorted(t for _,t in B[0,v] if t!=b)
        cycle = [0,a,b,c,c-a,c-b]
        assert len(set(cycle))==6
        slots.update(cycle)
        for i in range(3):
            x,y = cycle[i:i+2]
            u,w = cycle[i+3],cycle[(i+4)%6]
            assert w-x==u-y and x!=w
            gaps.add(abs(w-x))
            lists.append([(x,w),(y,u)] if x<w else [(w,x),(u,y)])
    assert len(gaps)==3*len(G) and len(slots)==1+m+2*len(G)
    idx = {s:i for i,s in enumerate(sorted(slots))}
    return len(idx),[[(idx[a],idx[b]) for a,b in g] for g in lists]


if __name__=='__main__':
    from random import Random
    import networkx as nx
    from torickernel import signed,bound
    rng = Random(182)
    for t in range(400):
        n = rng.randrange(1,8)
        pairs = [[(rng.randrange(n) if rng.randrange(6) else None,
                   rng.randrange(n) if rng.randrange(6) else None)
                  for j in range(rng.randrange(1,5 if i<2 else 3))]
                 for i in range(rng.randrange(1,5))]
        assert rank(n,pairs)==signed(pairs)==shared_rank(n,pairs),pairs
    print('400 signed rank comparisons passed')
    for G in [nx.complete_graph(4),nx.complete_bipartite_graph(3,3),nx.circular_ladder_graph(3)]:
        n,pairs = hexagons(G)
        assert rank(n,pairs)==n
        for mask in range(1<<len(G)):
            chosen = {i for i in range(len(G)) if mask>>i&1}
            P = {3*i+j for i in chosen for j in range(3)}
            score = bound(n,pairs,set(range(n)),P)
            assert (score is not None)==(G.subgraph(chosen).number_of_edges()==0)
            if score is not None:
                assert score==2*len(pairs)-len(chosen)
    print('three cubic reductions passed')
