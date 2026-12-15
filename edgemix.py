"""Edge mixing in paired matrices. Python 3.10+, NetworkX, slotforest.py."""
from fractions import Fraction
from functools import lru_cache
from random import Random
import networkx as nx
from slotforest import oracle


def independent(rows):
    pivots = {}
    for row in rows:
        v = list(map(Fraction,row))
        for i in range(len(v)):
            x = v[i]
            if x:
                if i not in pivots:
                    pivots[i] = [y/x for y in v]
                    break
                v = [a-x*b for a,b in zip(v,pivots[i])]
        else:
            return False
    return True


def mixed_rank(G,L,K,V,D,constant=True):
    """Rows of rational D follow list(G.edges())."""
    edges = list(G.edges())
    assert len(D)==len(edges)
    # Negative labels encode fixed vertex and constant slots.
    ground = set(range(len(D))) | {-2-i for i in V}
    if constant:
        ground.add(-1)

    @lru_cache(None)
    def left(X):
        return oracle(G,L,K,{-2-i for i in X if i<-1},
                      {edges[i] for i in X if i>=0},-1 in X,True)==len(X)

    @lru_cache(None)
    def right(X):
        return independent(D[i] for i in X if i>=0)

    chosen = frozenset()
    while True:
        out = ground-chosen
        queue = [i for i in out if right(chosen|{i})]
        parent = dict.fromkeys(queue)
        for i in queue:
            if i in chosen:
                nxt = [j for j in out if right((chosen-{i})|{j})]
            elif left(chosen|{i}):
                while i is not None:
                    chosen = chosen ^ {i}
                    i = parent[i]
                break
            else:
                nxt = [j for j in chosen if left((chosen-{j})|{i})]
            for j in nxt:
                if j not in parent:
                    queue.append(j)
                    parent[j] = i
        else:
            return len(chosen)


def direct(G,L,K,V,D,constant):
    # Build actual linear combinations, then expand signed minors over Z.
    from collections import Counter
    n = len(G)
    rows = []
    index = {frozenset(e):k for k,e in enumerate(G.edges())}
    for i in sorted(L):
        row = [(j,(i,j),1) for j in G[i] if j in V]
        if constant:
            row.append((n,(i,i),1))
        rows.append(row)
    for i in sorted(K):
        row = [(i,(i,i),1)] if i in V else []
        for j in G[i]:
            for k,w in enumerate(D[index[frozenset((i,j))]]):
                if w:
                    row.append((n+1+k,(i,j),w))
        rows.append(row)
    states = {(0,()):1}
    for row in rows:
        nxt = Counter()
        for (mask,mon),val in states.items():
            for j,x,w in row:
                if not mask & (1<<j):
                    sign = (-1)**((mask>>j).bit_count())
                    nxt[mask|(1<<j),tuple(sorted(mon+(x,)))] += sign*w*val
        if any(nxt.values()):
            states = {k:v for k,v in nxt.items() if v}
    return next(iter(states))[0].bit_count()


if __name__ == '__main__':
    rng = Random(142)
    assert not independent([[-1,0,-1],[1,0,1]])
    count = 0
    for G in nx.graph_atlas_g():
        n = len(G)
        if not 2<=n<=5 or not G.number_of_edges():
            continue
        for trial in range(40):
            L,K,V = [{i for i in G if trial%5==0 or rng.randrange(4)} for _ in range(3)]
            k = rng.randrange(1,n+1)
            if trial%2:
                D = [[rng.choice([-1,0,1]) for _ in range(k)] for e in G.edges()]
            else:
                D = [[int(j==p) for j in range(k)]
                     for p in (rng.randrange(k) for e in G.edges())]
            args = G,L,K,V,D,trial%4!=3
            a = mixed_rank(*args)
            b = direct(*args)
            assert a==b,(list(G.edges()),args[1:],a,b)
            count += 1
    print('signed comparisons',count)
