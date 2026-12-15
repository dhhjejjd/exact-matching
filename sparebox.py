"""Shared spare supplies for factor-critical sites. See sparebox.md.

NetworkX, Python 3.10+. No directed grid finder or symbolic algebra.
The application to colorpoly is through the project() routine there.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random

import networkx as nx

from foldspan import good


def cut_lists(D, sources, terminals, k):
    """One list per terminal. At most 4**k entries of size < k.

    D has unit vertex capacities, terminals and sources included.
    Work backwards, cutting only the split arcs.
    """
    if k < 1:
        raise ValueError('positive rank budget needed')
    sink, root = object(), object()
    N = nx.DiGraph()
    inf = len(D)+k+1
    N.add_nodes_from([root,sink])
    for v in D:
        N.add_edge((v,0),(v,1),capacity=1)
    for u,v in D.edges:
        N.add_edge((v,1),(u,0),capacity=inf)
    for s in sources:
        N.add_edge((s,1),sink,capacity=inf)

    def visit(forced, left):
        for a in forced:
            N.add_edge(root,a,capacity=inf)
        F = nx.algorithms.flow.preflow_push(N,root,sink)
        for a in forced:
            N.remove_edge(root,a)
        if F.graph['flow_value'] > left:
            return
        # Complement of the residual ancestors of the sink.
        reaches = {sink}
        order = [sink]
        for u in order:
            for v,e in F.pred[u].items():
                if v not in reaches and e['flow'] < e['capacity']:
                    reaches.add(v)
                    order.append(v)
        cut = {v for v in D if (v,0) not in reaches and (v,1) in reaches
               and N.has_edge((v,0),(v,1))}
        assert len(cut)==F.graph['flow_value']
        if not cut:
            yield frozenset()
            return
        x = next(iter(cut))
        a,b = (x,0),(x,1)
        N.remove_edge(a,b)
        for C in visit(forced,left-1):
            yield C | {x}
        N.add_edge(a,b,capacity=1)
        yield from visit(forced | {b},left)

    return {v:frozenset(visit({(v,0)},k-1)) for v in terminals}


def profiles(sig, count):
    names = {v for family in sig.values() for C in family for v in C}
    ids = {v:i for i,v in enumerate(sorted(names))}
    bits = max(len(ids)-1,0).bit_length()
    bound = count*max((sum(map(len,F)) for F in sig.values()),default=0)
    for mask in combinations(range(bits),min(bits,max(0,bound-1))):
        x = sum(1<<i for i in mask)
        yield {v:frozenset(frozenset(ids[u]&x for u in C) for C in F)
               for v,F in sig.items()}


def passes(fixed, groups):
    """fixed must stay in EVERY simultaneous omission."""
    for skip in product(*(range(len(G)) for G in groups)):
        sub = list(fixed)
        sub.extend(p for G,j in zip(groups,skip) for i,p in enumerate(G) if i!=j)
        if not good(sub):
            return False
    return True


def supports(G, Q, sites, P, t, stats):
    """Boxes of all supplies not occupied by the sites.

    First t must be in P. Both leading and spare tuples are unordered
    here, so their coordinate domains can be permuted separately.
    """
    r = len(Q)-len(sites)
    if t>r:
        return
    supplies = set(Q)
    markers = [-i-1 for i in range(len(sites))]
    B = nx.Graph()
    B.add_nodes_from(Q)
    B.add_nodes_from(markers)
    ports = {}
    for i,S in enumerate(sites):
        for v in S:
            adj = set(G[v]) & supplies
            if adj:
                ports[v] = adj
                B.add_edges_from((markers[i],q) for q in adj)
    mate = nx.bipartite.maximum_matching(B,top_nodes=markers)
    if len(mate)!=2*len(markers):
        return
    if r==0:
        yield (),()
        return
    D = nx.DiGraph()
    D.add_nodes_from(Q)
    D.add_nodes_from(ports)
    D.add_edges_from((q,mate[z]) for z in markers for q in B[z] if q!=mate[z])
    D.add_edges_from((q,v) for v,U in ports.items() for q in U)
    sig = cut_lists(D,supplies-set(mate),D,r)
    seen = set()
    for label in profiles(sig,r+r//2):
        stats['hashes'] += 1
        classes = defaultdict(set)
        for q in Q:
            classes[label[q]].add(q)
        options = defaultdict(set)
        for i,S in enumerate(sites):
            avail = {label[v] for v in S if v in ports}
            for k in range(3,r-t+2,2):
                for G0 in combinations(avail,k):
                    group = frozenset(G0)
                    if not all(good(G0[:j]+G0[j+1:]) for j in range(k)):
                        continue
                    M = G.subgraph(S).copy()
                    for j,p in enumerate(G0):
                        M.add_node(-1-j)
                        M.add_edges_from((-1-j,v) for v in S if v in ports and label[v]==p)
                    if len(nx.max_weight_matching(M,maxcardinality=True))*2==len(M):
                        options[group].add(i)

        def active(start,groups,used,rem):
            if groups:
                A = nx.Graph()
                indices = [-1-i for i in range(len(groups))]
                A.add_nodes_from(indices)
                for z,g in zip(indices,groups):
                    A.add_edges_from((z,i) for i in options[g])
                if len(nx.bipartite.maximum_matching(A,top_nodes=indices))<2*len(groups):
                    return
            yield groups,used,rem
            for i in range(start,len(candidates)):
                g = candidates[i]
                if len(g)-1<=rem-t and not (g & used):
                    yield from active(i+1,groups+[g],used|g,rem+1-len(g))

        candidates = list(options)
        for groups,used,a in active(0,[],set(),r):
            for fixed in combinations(classes.keys()-used,a):
                if not passes(fixed,[tuple(g) for g in groups]):
                    continue
                for front in combinations(fixed,t):
                    lead = tuple(sorted(tuple(sorted(classes[p]&P)) for p in front))
                    if not all(lead):
                        continue
                    tail = tuple(sorted(tuple(sorted(classes[p])) for p in fixed if p not in front))
                    if (lead,tail) not in seen:
                        seen.add((lead,tail))
                        stats['boxes'] += 1
                        stats['active sites'] += len(groups)
                        yield lead,tail


def project(H,P,L,t,cap,stats):
    """The full suffix projection of colorpoly, using shared spares."""
    from bladecore import regions
    def new(G,n):
        start = max(G,default=-1)+1
        V = list(range(start,start+n))
        G.add_nodes_from(V)
        return V
    if t==0:
        yield (),H
        return
    F = H.copy()
    clique = set(new(F,len(H)+2+t%2))
    F.add_edges_from(combinations(clique,2))
    F.add_edges_from(product(clique,L))
    Q,parts = regions(F,P)
    if not t<=len(Q)-len(parts)<=cap:
        return
    assert not clique.intersection(Q)
    sites = [S for S in parts if S.isdisjoint(clique)]
    assert all(S.isdisjoint(L) for S in sites)
    base = H.copy()
    for S in sites:
        base.remove_nodes_from(S)
    shadow = dict(zip(Q,new(base,len(Q))))
    base.add_edges_from(shadow.items())
    for lead,tail in supports(H,Q,sites,P,t,stats):
        R = base.copy()
        for z,A in zip(new(R,len(tail)),tail):
            R.add_edges_from((z,shadow[q]) for q in A)
        yield lead,R


def check():
    from bladecore import perfect
    from cuttensor import ranks
    rng = Random(631)
    tested = 0
    for _ in range(25):
        D = nx.gnp_random_graph(9,.26,seed=rng,directed=True)
        S = set(rng.sample(range(9),4))
        sig = cut_lists(D,S,D,4)
        rank = ranks(D,S)
        assert all(len(F)<=4**4 for F in sig.values())
        for k in range(1,5):
            for X in combinations(D,k):
                assert good([sig[v] for v in X])==(rank(frozenset(X))==k)
                tested += 1

    # Compare complete spare-set relations, including simultaneous
    # multi-exit uses of two sites. No oracle for all omissions needed.
    total = 0
    for i in range(20):
        Q = list(range(6))
        sites = [set(range(6,9)),set(range(9,14))]
        H = nx.Graph()
        H.add_nodes_from(Q)
        for S in sites:
            nx.add_cycle(H,sorted(S))
            H.add_edges_from((v,q) for v in S for q in Q if rng.random()<.31)
        if i==0:
            H.add_edges_from(zip([6,7,8,9,10,11],Q))
        got = set()
        for a,b in supports(H,Q,sites,set(Q),0,Counter()):
            got.update(frozenset(T) for T in product(*b))
        expected = {frozenset(X) for k in range(0,5,2) for X in combinations(Q,k)
                    if perfect(H.subgraph(set(H)-set(X)))}
        assert got==expected
        total += len(got)
        if i==0:
            assert frozenset() in got

    # A false triple when the spare names can vary by omission.
    C = nx.cycle_graph(5)
    E = nx.Graph()
    E.add_nodes_from(range(5))
    E.add_edges_from([(0,3),(1,3),(2,4)])
    def ok(G,U):
        return perfect(G.subgraph(set(G)-set(U)))
    for i in range(3):
        assert any(ok(E,(set(range(3))-{i})|{j}) for j in (3,4))
    assert {k for k in (1,3,5) for T in combinations(C,k)
            if ok(C,T) and ok(E,T)}=={1,5}
    # All edges live, with just two disjoint exterior edges.
    E.remove_edge(1,3)
    links = [(i,i) for i in C]+[(0,1),(2,1)]
    def exits(k):
        for F in combinations(links,k):
            A = {x for x,y in F}
            B = {y for x,y in F}
            if len(A)==len(B)==k and ok(E,B):
                yield A,F
    for i in range(3):
        assert any(set(range(3))-{i}<=A for A,F in exits(3))
    assert not any(ok(C,A) for A,F in exits(3))
    G = nx.disjoint_union(C,E)
    G.add_edges_from((x,y+5) for x,y in links)
    assert all(perfect(G.subgraph(set(G)-{x,y})) for x,y in G.edges)
    # Exhaust all rank-four matroids on six labels by basis exchange.
    # Two groups of two slots, ordinary options 0,1 and 2,3, extra
    # choices from 4,5. Compare all wildcards to actual expansions.
    sets = [frozenset(B) for B in combinations(range(6),4)]
    count = trials = 0
    for bits in range(1,1<<len(sets)):
        bases = {B for i,B in enumerate(sets) if (bits>>i)&1}
        if any(not any((A-{u})|{v} in bases for v in B-A)
               for A in bases for B in bases for u in A-B):
            continue
        count += 1
        for extra in product([4,5],repeat=4):
            def possible(i,j,wild):
                left = {0,1,*extra[:2]} if wild else {i,extra[i]}
                right = {2,3,*extra[2:]} if wild else {j,extra[j]}
                return any(frozenset([1-i,5-j,x,y]) in bases
                           for x in left for y in right)
            if all(possible(i,j,True) for i,j in product((0,1),(2,3))):
                trials += 1
                assert any(possible(i,j,False) for i,j in product((0,1),(2,3)))
    print('Matroid check:',count,'basis families,',trials,'passing patterns.')
    print('Passed',tested,'linkage checks,',total,'spare sets on 20 instances,'
          ' and pentagon obstruction.')


if __name__=='__main__':
    check()
