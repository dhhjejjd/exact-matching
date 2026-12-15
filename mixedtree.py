"""Selective blossom expansion for nonnegative costs, see mixedtree.md.

Edge indices distinguish parallel copies. Neighboring oddspan supplies
the NetworkX dual adapter and an independent certificate check.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random

from oddspan import certificate, crosses, graph, optimum, verify, subset_leaf
from foldspan import assign, brute
from colorpoly import solve as spectrum


def paid_leaf(n, edges, limit):
    """Replace positive integer costs by red-blue alternating paths."""
    blue,red = set(),set()
    roles = [blue,red]
    owner = {}
    size = n
    for j,(u,v,w) in enumerate(edges):
        if w>limit:
            continue
        more = max(0,2*w-2)
        path = [u,*range(size,size+more),v]
        size += more
        for i,(a,b) in enumerate(zip(path,path[1:])):
            c = int(w>0 and i%2==0)
            pair = tuple(sorted((a,b)))
            roles[c].add(pair)
            if not i:
                owner[c,pair] = j
    found = spectrum(size,blue,red)
    return {w:tuple(owner[c,e] for c,S in enumerate(M) for e in S if (c,e) in owner)
            for w,M in found.items()}


def mixed(n,edges,X):
    """Some perfect matching spends inside X and crosses at least thrice."""
    V = frozenset(range(n))
    H = graph(n,[(u,v,int(crosses(X,u,v))) for u,v,w in edges],-1)
    for u,v,w in edges:
        if w and u in X and v in X:
            q = optimum(H.subgraph(V-{u,v}))
            if q is not None and q>=3:
                return True
    return False


def patterns(front,budget):
    """Separate any two disjoint sets of at most budget names in total."""
    n = len(front)
    if not budget or not n:
        yield frozenset()
        return
    bits = (n-1).bit_length()
    for I in combinations(range(bits),min(bits,budget-1)):
        mask = sum(1<<i for i in I)
        classes = defaultdict(list)
        for i,X in enumerate(front):
            classes[i & mask].append(X)
        parts = list(classes.values())
        for code in range(1<<len(parts)):
            yield frozenset(X for i,L in enumerate(parts) if code>>i & 1 for X in L)


def solve(n,edges,z=None,stats=None):
    """Return cost -> tuple of original edge indices for nonnegative integers."""
    if stats is None:
        stats = Counter()
    if any(w<0 or not isinstance(w,int) for _,_,w in edges):
        raise ValueError('nonnegative integer costs needed')
    if not n:
        return {0:()}
    K = optimum(graph(n,edges,-1))
    if K is None:
        return {}
    if z is None:
        z = certificate(n,edges,-1,K)
    else:
        verify(n,edges,-1,K,z)
    V = frozenset(range(n))
    children = defaultdict(list)
    order = sorted([*z,V],key=lambda S:(len(S),sorted(S)))
    for X in order[:-1]:
        children[next(Y for Y in order if X<Y)].append(X)
    risk = {X for X in z if mixed(n,edges,X)}
    stats['risky cuts'] += len(risk)
    G = graph(n,edges,-1)
    table = defaultdict(lambda:defaultdict(dict))

    def clusters(front,j,charge):
        yield front
        for i in range(j,len(front)):
            X = front[i]
            if X in risk and z[X]+charge<=K:
                yield from clusters(front[:i]+tuple(children[X])+front[i+1:],
                                    i,charge+z[X])

    for top in order:
        stats['degree'] = max(stats['degree'],len(children[top]))
        stats['risk degree'] = max(stats['risk degree'],len(risk.intersection(children[top])))
        if top==V:
            fixed = [None]
        else:
            fixed = [i for i,(u,v,w) in enumerate(edges) if crosses(top,u,v)
                     and optimum(G.subgraph(V-top-{u,v})) is not None]
        if not fixed:
            continue
        for front in clusters(tuple(children[top]),0,0):
            stats['clusters'] += 1
            inside = {v:X for X in front for v in X}
            for contract in patterns(front,K):
                stats['patterns'] += 1
                opened = top-frozenset().union(*contract)
                groups = [frozenset([v]) for v in sorted(opened)] + list(contract)
                if top!=V:
                    groups.append(V-top)
                name = {v:i for i,S in enumerate(groups) for v in S}
                for f in fixed:
                    local,lift = [],[]
                    for i,(u,v,w) in enumerate(edges):
                        a,b = name[u],name[v]
                        if a==b or ((u not in top or v not in top) and i!=f):
                            continue
                        if w and u in inside and inside[u]==inside.get(v):
                            continue
                        choices = [table[inside[x]][i].values() for x in (u,v)
                                   if x in inside and inside[x] in contract]
                        for parts in product(*choices):
                            J = frozenset([i]).union(*parts)
                            c = sum(edges[j][2] for j in J)
                            if c<=K:
                                local.append((a,b,c))
                                lift.append(J)
                    lo = optimum(graph(len(groups),local,1))
                    if lo is None:
                        continue
                    hi = optimum(graph(len(groups),local,-1))
                    assert hi<=K
                    if all(q in table[top][f] for q in range(-lo,hi+1)):
                        continue
                    stats['leaf calls'] += 1
                    if len(groups)<=2*K+2:
                        stats['tiny leaves'] += 1
                        answers = subset_leaf(len(groups),local)
                    else:
                        answers = paid_leaf(len(groups),local,K)
                    for q,M in answers.items():
                        J = frozenset().union(*(lift[i] for i in M))
                        assert sum(edges[j][2] for j in J)==q
                        assert f is None or f in J
                        table[top][f][q] = J
    return {q:tuple(sorted(M)) for q,M in table[V][None].items()}


def signed(n,edges):
    """Reduction with budget twice the gap above the fractional minimum."""
    if not n:
        return {0:()}
    if optimum(graph(n,edges,1)) is None:
        return {}
    p = assign(n,edges,1)
    F = [(u,v,2*w-p[u]-p[v]) for u,v,w in edges]
    return {(q+sum(p))//2:M for q,M in solve(n,F).items()}


def check_answer(n,E,ans):
    assert set(ans)==brute(n,E)
    for q,M in ans.items():
        assert sum(E[j][2] for j in M)==q
        assert sorted(x for j in M for x in E[j][:2])==list(range(n))


def star(m,h,q=5,double=False,dense=False):
    """h hubs first, followed by m q-cycles of the note."""
    assert q>=5 and q%2 and 0<h<=m and not (m-h)%2
    edges,z = [],{}
    positives = []
    for i in range(m):
        a = h+q*i
        z[frozenset(range(a,a+q))] = 1
        edges.extend((a+j,a+(j+1)%q,int(j==q-2)) for j in range(q))
        edges.extend((v,a+j,0) for v in range(h) for j in ([0,2] if double else [0]))
        P = [a+j for j in range(1,q,2)]+[a+q-1]
        if dense:
            edges.extend((v,u,0) for v in range(a,a+q-1,2) for u in P
                         if (u-v)%q not in (1,q-1))
        edges.extend((v,u,0) for v in P for u in positives)
        positives.extend(P)
    return h+m*q,edges,z


def check_stars():
    """Cycle certificates and actual matchings, independent of the DP."""
    import networkx as nx
    m,h = 10,2
    for q,double in product((5,7),(False,True)):
        n,E,z = star(m,h,q,double,True)
        G = graph(n,E,-1)
        assert optimum(G)==h
        verify(n,E,-1,h,z)
        def v(i,j):
            return h+q*i+j
        for i in range(m):
            others = [a for a in range(m) if a!=i]
            small = [v(i,j) for j in range(q)]
            large = []
            for u,group in enumerate([others[:2],others[2:]]):
                large.append(u)
                for j,a in enumerate(group):
                    order = [0]+list(reversed(range(1,q)))
                    if j==len(group)-1:
                        order.reverse()
                    elif j:
                        order = list(reversed(range(q-1)))+[q-1]
                    large.extend(v(a,b) for b in order)
            assert sorted(small+large)==list(range(n))
            arcs = [(x,y) for L in (small,large) for x,y in zip(L,L[1:]+L[:1])]
            assert sum(G[x][y]['weight'] for x,y in arcs)==2*h+1
            assert all(sum(crosses(X,x,y) for x,y in arcs)==2*int(v(i,0) not in X)
                       for X in z)
            # One exceptional site, with two hub hits or one.
            selected = [(0,v(i,0))]
            if double:
                selected.extend([(1,v(i,2)),(v(i,q-2),v(i,q-1))])
            else:
                a = others[0]
                selected.extend([(1,v(a,0)),(v(a,q-2),v(a,q-1))])
            selected.extend([(v(i,1),v(others[-1],1)),
                             (v(i,q-1),v(others[-2],1))] if not double else
                            [(v(i,1),v(others[-1],1))])
            assert all(G.has_edge(x,y) for x,y in selected)
            T = {a for e in selected for a in e}
            assert len(T)==2*len(selected)
            assert nx.algorithms.matching.is_perfect_matching(
                G.subgraph(set(G)-T),
                nx.max_weight_matching(G.subgraph(set(G)-T),maxcardinality=True))
    print('Passed 40 forced-cut certificates and completions on dense stars.')


def check():
    check_stars()
    rng = Random(629)
    stats = Counter()
    for i in range(18):
        n = 4 if i<10 else 6
        E = [(u,v,int(rng.random()<.28)) for u,v in combinations(range(n),2)
             if rng.random()<.54 or (u%2==0 and v==u+1)]
        check_answer(n,E,solve(n,E,stats=stats))
    E = [(0,1,2),(0,1,0),(2,3,0),(0,2,0),(1,3,1)]
    check_answer(4,E,paid_leaf(4,E,2))
    check_answer(4,E,solve(4,E,stats=stats))
    check_answer(4,[(u,v,w-7) for u,v,w in E],
                 signed(4,[(u,v,w-7) for u,v,w in E]))
    z = {frozenset(range(1,8)):1,frozenset(range(1,6)):1}
    pairs = [(0,1),(2,3),(4,5),(6,7),(8,9),(0,3),(4,8),(5,9),
             (1,2),(7,9),(0,6),(5,7),(1,8)]
    E = [(u,v,sum(u in X and v in X for X in z)) for u,v in pairs]
    check_answer(10,E,solve(10,E,z,stats))
    for m,h,q,double in [(3,1,5,False),(4,2,5,True),(3,1,7,False)]:
        n,E,z = star(m,h,q,double)
        branch = Counter()
        check_answer(n,E,solve(n,E,z,branch))
        assert branch['risk degree']==m*double
    print('Passed spectra, witness indices, signed, parallel, nested and star cases.',dict(stats))


if __name__=='__main__':
    check()
