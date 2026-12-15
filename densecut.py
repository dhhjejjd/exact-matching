"""One-source transfer rank with tied delays. Python 3.10+, NetworkX."""
from collections import Counter, defaultdict
from itertools import product
from functools import lru_cache
from fractions import Fraction
from random import Random
import networkx as nx
from timelift import prepare, flow, common, linkage, symbolic


def basis(vectors):
    # Yield original vectors, never the scaled elimination intermediates.
    pivots = {}
    for row in vectors:
        v = {i:Fraction(x) for i,x in row.items() if x}
        while v:
            i = min(v)
            if i not in pivots:
                pivots[i] = {j:x/v[i] for j,x in v.items()}
                yield row
                break
            c = v[i]
            for j,x in pivots[i].items():
                a = v.get(j,0)-c*x
                if a:
                    v[j] = a
                else:
                    v.pop(j,None)


def wedge(items):
    if len(set(items))!=len(items):
        return 0,()
    neg = sum(u>v for i,u in enumerate(items) for v in items[i+1:])
    return (-1)**neg,tuple(sorted(items))


def quotient(rows,slots):
    # Map each slot to zero or (component,sign,exponent vector).
    adj = defaultdict(list)
    pins = set()
    for A,label in rows:
        if len(A)==1:
            pins.add(A[0])
        else:
            a,b = A
            adj[a].append((b,label,-1))
            adj[b].append((a,label,1))
    val = {}
    rank = len(slots)
    for root in sorted(slots):
        if root in val:
            continue
        val[root] = (root,1,Counter())
        nodes = [root]
        forced = False
        for v in nodes:
            forced |= v in pins
            _,sign,old = val[v]
            for u,key,delta in adj[v]:
                new = old.copy()
                new[key] += delta
                want = (root,-sign,new)
                if u not in val:
                    val[u] = want
                    nodes.append(u)
                elif val[u]!=want:
                    forced = True
        if forced:
            for v in nodes:
                val[v] = None
        else:
            rank -= 1
    return val if rank==len(rows) else None


def dense_test(data,arcs):
    prefix,label,cut,parents = data
    sparse,items,slots = [],[],set()
    for e in arcs:
        u,d = cut[e]
        A = sorted(t+d for t in prefix[u])
        slots.update(A)
        if len(A)<=2:
            sparse.append((A,label[u]))
        else:
            items.append((u,d))
    if len(slots)<len(arcs):
        return False
    proj = quotient(sparse,slots)
    if proj is None:
        return False
    if not items:
        return True
    sign,start = wedge(items)
    if not sign:
        return False
    vectors = [{start:sign}]
    for u in reversed(range(len(prefix))):
        if len(prefix[u])<3:
            continue
        def expand(old):
            for vec in old:
                groups = defaultdict(Counter)
                for state,c in vec.items():
                    use = [i for i,(v,_) in enumerate(state) if v==u]
                    for choice in product(parents[u],repeat=len(use)):
                        new = list(state)
                        for i,(v,d) in zip(use,choice):
                            new[i] = (v,state[i][1]+d)
                        sign,key = wedge(new)
                        if sign:
                            groups[tuple(sorted(choice))][key] += sign*c
                yield from groups.values()
        vectors = list(basis(expand(vectors)))
        if not vectors:
            return False
    for vec in vectors:
        out = Counter()
        for state,c in vec.items():
            for times in product(*(prefix[u] for u,d in state)):
                ids,exps,f = [],Counter(),c
                for (u,d),t in zip(state,times):
                    val = proj[t+d]
                    if val is None:
                        f = 0
                        break
                    root,sign,p = val
                    f *= sign
                    ids.append(root)
                    exps.update(p)
                    if t!=prefix[u][0]:
                        exps[label[u]] += 1
                if f:
                    sign,key = wedge(ids)
                    if sign:
                        out[key,tuple(sorted((i,a) for i,a in exps.items() if a))] += sign*f
        if any(out.values()):
            return True
    return False


def two_layer(H,prefix,suffix):
    mixed = {v for v in H if len(prefix[v])>1 and len(suffix[v])>1}
    if any(len(suffix[v])!=2 for v in mixed):
        return False
    pairs = set()
    for u,v in H.edges:
        if v in mixed and u not in mixed:
            d = prefix[u][0]+H[u][v]['d']
            pairs.add(tuple(sorted(t+d for t in suffix[v])))
    columns = [{(0,a):-1,(0,b):1,(1,b-a):1} for a,b in pairs]
    return len(list(basis(columns)))==len(pairs)


def exact(G,s,targets,stats=None):
    H,Y = prepare(G,s,targets)
    if not Y:
        return 0
    order = list(nx.topological_sort(H))
    ids = {v:i for i,v in enumerate(order)}
    prefix,suffix,label,parents = {},{},{},{}
    for u in order:
        parents[ids[u]] = [(ids[v],H[v][u]['d']) for v in H.predecessors(u)]
        prefix[u] = [0] if u==s else sorted({t+H[v][u]['d']
            for v in H.predecessors(u) for t in prefix[v]})
        label[u] = None
        if len(prefix[u])==2:
            labels = {label[v] for v in H.predecessors(u)}
            label[u] = next(iter(labels)) if len(labels)==1 and None not in labels else ids[u]
    for u in reversed(order):
        suffix[u] = {0} if u in Y else {t+H[u][v]['d'] for v in H[u] for t in suffix[v]}
    if stats is not None:
        stats['layers'] = two_layer(H,prefix,suffix)
        stats['dense'] = any(len(prefix[v])>=3 and len(suffix[v])>=2 for v in H)
    if len(suffix[s])==1:
        return 1
    down = H.subgraph([u for u in H if len(suffix[u])==1])
    cut = {(u,v):(ids[u],H[u][v]['d']+min(suffix[v]))
           for u,v in H.edges if u not in down and v in down}
    data = [prefix[v] for v in order],[label[v] for v in order],cut,parents
    @lru_cache(None)
    def A(I):
        return dense_test(data,I)
    @lru_cache(None)
    def B(I):
        return flow(down,down.edges,[v for u,v in I],Y)==len(I)
    return len(common(set(cut),A,B))


if __name__=='__main__':
    rng = Random(871)
    counts = Counter()
    def verify(G,X):
        stats = {}
        h = exact(G,0,X,stats)
        ref = symbolic(G,0,X)
        assert h==ref,(list(G.edges(data=True)),h,ref)
        if stats.get('layers'):
            assert linkage(G,0,X)[0]==h
        counts[stats.get('dense'),stats.get('layers')] += 1
    for _ in range(240):
        G = nx.DiGraph()
        G.add_nodes_from(range(8))
        for i in G:
            for j in range(i+1,8):
                if rng.random()<0.43:
                    G.add_edge(i,j,d=rng.randrange(3))
        verify(G,{4,5,6,7})
    print('checks by (dense, layer criterion)',counts)
    # P with delays {0,2,4}, Q with delays {0,1}.
    # Build branches, then sinks carrying P,zP,Q,z^2 Q,z^4 Q.
    G = nx.DiGraph()
    for v,times in [(1,[0,2,4]),(2,[0,1])]:
        for t in times:
            u = 20+5*v+t
            G.add_edge(0,u,d=t)
            G.add_edge(u,v,d=0)
    for v,(u,t) in enumerate([(1,0),(1,1),(2,0),(2,2),(2,4)],3):
        G.add_edge(u,v,d=t)
    X = set(range(3,8))
    assert linkage(G,0,X)[0]==5 and exact(G,0,X)==4
    for x in X:
        verify(G,X-{x})
    print('mixed cancellation verified')
    # Wide prefix supports, but only two remaining delays per channel.
    for gap in (1,2,5):
        G = nx.DiGraph()
        for v in (1,2):
            for t in range(5):
                u = 10*v+t
                G.add_edge(0,u,d=t)
                G.add_edge(u,v,d=0)
            G.add_edge(v,2*v+1,d=0)
            G.add_edge(v,2*v+2,d=gap)
        stats = {}
        X = {3,4,5,6}
        assert exact(G,0,X,stats)==symbolic(G,0,X)==linkage(G,0,X)[0]
        assert stats['layers'] and stats['dense']
    print('common gap verified')

