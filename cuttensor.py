"""Transfer identities through cuts with few backward heads. See cuttensor.md.
Only independent directed arc variables. NetworkX and Python 3.10+.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations

import networkx as nx


def ranks(D, terminals):
    """Rank of transfer rows from distinct unit injections, by linkage."""
    flow = nx.DiGraph()
    source,sink = object(),object()
    for v in D:
        flow.add_edge((v,0),(v,1),capacity=1)
    for u,v in D.edges:
        flow.add_edge((u,1),(v,0),capacity=1)
    for v in terminals:
        flow.add_edge(source,(v,0),capacity=1)
    flow.add_nodes_from([source,sink])

    @lru_cache(None)
    def rank(S):
        for v in S:
            flow.add_edge((v,1),sink,capacity=1)
        k = nx.maximum_flow_value(flow,source,sink)
        for v in S:
            flow.remove_edge((v,1),sink)
        return k
    return rank


def thin(edges, left, right, r, stats):
    """Keep a spanning list of outer products."""
    def rank(L,k):
        return (left,right)[k](frozenset(e[k] for e in L))

    def visit(L):
        if not L:
            return []
        d,e = rank(L,0),rank(L,1)
        if not d or not e:
            return []
        if d==1 or e==1:
            k = int(d==1)
            basis = []
            for a in L:
                if not rank([a],1-k):
                    continue
                if rank(basis+[a],k)>len(basis):
                    basis.append(a)
            return basis
        bound = d-1+(r+r*e)*(e-1)
        if len(L)<=bound:
            return L
        uniform,groups = [],defaultdict(list)
        for a in L:
            blocked = False
            for k,s in enumerate((d,e)):
                h = min(s-1,len(uniform))
                for I in combinations(range(len(uniform)),h):
                    if rank([uniform[j] for j in I]+[a],k)<=h:
                        groups[k,I].append(a)
                        blocked = True
                        break
                if blocked:
                    break
            if not blocked:
                uniform.append(a)
                if len(uniform)>bound:
                    stats['tensor'] = stats.get('tensor',0)+1
                    return uniform
        out = list(uniform)
        for sub in groups.values():
            out.extend(visit(sub))
        return out
    return visit(list(edges))


def cut(D,L,inputs,outputs,stats):
    """Modify a digraph, retaining the generic transfer to outputs."""
    R = set(D)-L
    forward = [(u,v) for u,v in D.edges if u in L and v in R]
    if not forward:
        return
    reverse = [(u,v) for u,v in D.edges if u in R and v in L]
    heads = {v for u,v in reverse}
    A = D.subgraph(L)
    B = D.subgraph(R).copy()
    proxies = {v:object() for v in heads}
    for u,v in reverse:
        B.add_edge(u,proxies[v])
    sources = (inputs & L) | heads
    sinks = (outputs & R) | set(proxies.values())
    if sources and sinks:
        keep = set(thin(forward,ranks(A,sources),ranks(B.reverse(),sinks),
                        len(sources),stats))
    else:
        keep = set()
    D.remove_edges_from(set(forward)-keep)


def frontier(D,L):
    return {v for u,v in D.edges if (u in L)!=(v in L)}


def path_bags(D,order,owner):
    """Route heads back to tails along a path. Include assigned markers."""
    L,prev,bags = set(),set(),[]
    for v in order:
        L.add(v)
        now = frontier(D,L)
        U = prev | now | {v}
        bag = frozenset(U | {owner[q] for q in U if q in owner})
        while bags and bags[-1]<=bag:
            bags.pop()
        if not bags or not bag<=bags[-1]:
            bags.append(bag)
        prev = now
    assert len(set(bags))==len(bags)
    T = nx.Graph()
    T.add_nodes_from(bags)
    T.add_edges_from(zip(bags,bags[1:]))
    return T


def prune(D,inputs,outputs,order=None):
    """Use an ordering of the vertices. Default is sorted within SCCs."""
    if order is None:
        C = nx.condensation(D)
        order = [q for v in nx.topological_sort(C) for q in sorted(C.nodes[v]['members'])]
    order = list(order)
    assert len(order)==len(D) and set(order)==set(D)
    D = D.copy()
    stats = {'before':len(D.edges),'b':0}
    L = set()
    for v in order[:-1]:
        L.add(v)
        a = len({y for x,y in D.edges if x not in L and y in L})
        b = len({y for x,y in D.edges if x in L and y not in L})
        stats['b'] = max(stats['b'],min(a,b))
        cut(D,L if a<=b else set(D)-L,set(inputs),set(outputs),stats)
    stats['after'] = len(D.edges)
    return D,order,stats


def marker_query(K,m,products,order=None):
    """K order is markers, assigned supplies, roots. Products are homogeneous."""
    supplies = set(range(m,len(K)))
    roots = set(range(2*m,len(K)))
    obs = {q for P in products for mask in P for q in range(m,2*m)
           if not (mask>>q)&1}
    D = nx.DiGraph()
    D.add_nodes_from(supplies)
    D.add_edges_from((q,m+i) for i in range(m) for q in K[i] if q!=m+i)
    D,order,stats = prune(D,roots,obs,order)
    J = nx.Graph()
    J.add_nodes_from(K)
    J.add_edges_from((i,m+i) for i in range(m))
    J.add_edges_from((q,v-m) for q,v in D.edges)
    tree = path_bags(D,order,{q:q-m for q in supplies-roots})
    return J,tree,stats


def check():
    from random import Random
    import sympy as sp
    from pfspace import span,mask
    from flowblade import width_basis

    rng = Random(1061)
    # Large matched crossing family. The left vectors are in a cyclic
    # network and the return arcs have a single head.
    A = list(range(2,19))
    B = list(range(19,36))
    D = nx.DiGraph()
    D.add_edges_from((i,a) for i in [0,1] for a in A)
    nx.add_cycle(D,A)
    D.add_edges_from(zip(A,B))
    D.add_edges_from((v,2) for v in B)
    D.add_edges_from((v,36) for v in B)
    # One measured output plus a feedback port gives two response vectors.
    stats = {}
    cut(D,{0,1,*A},{0,1},{36},stats)
    keep = [(u,v) for u,v in D.edges if u in A and v in B]
    assert stats['tensor']==1 and len(keep)==12
    # Independent rank witness by direct rational evaluation.
    M = 99*sp.eye(len(A))
    for j in range(len(A)):
        M[j,j-1] = -1
    X = M.inv()*sp.Matrix([[rng.randrange(101),rng.randrange(101),int(i==2)]
                           for i in A])
    Y = sp.Matrix([[rng.randrange(101) for _ in range(2)] for _ in B])
    assert sp.Matrix([[X[A.index(a),i]*Y[B.index(b),j] for i in range(3)
                       for j in range(2)] for a,b in keep]).rank()==6

    # Independently compare complete joint spans of degree-two products
    # before and after cuts, using the SAME minors in both graphs.
    def rows(G,P,tree=None):
        return [[z.get(j,0) for j in range(len(P))] for z in span(G,P,tree)]
    removed = 0
    for _ in range(26):
        m = 4
        K = nx.Graph()
        K.add_nodes_from(range(2*m+2))
        K.add_edges_from((i,m+i) for i in range(m))
        K.add_edges_from((i,q) for i in range(m) for q in range(m,2*m+2)
                         if rng.random()<.42)
        whole = mask(range(2*m))
        vals = [whole]+[(whole^(1<<(m+i)))|(1<<q) for i in (0,1)
                        for q in (2*m,2*m+1)]
        P = [(x,y) for j,x in enumerate(vals) for y in vals[j:]]
        order = list(range(m,2*m+2))
        rng.shuffle(order)
        J,tree,s = marker_query(K,m,P,order)
        removed += s['before']-s['after']
        for v in J:
            assert nx.is_connected(tree.subgraph([W for W in tree if v in W]))
        assert all(any(u in W and v in W for W in tree) for u,v in J.edges)
        L,R = rows(K,P),rows(J,P,tree)
        assert len(L)==len(R)==sp.Matrix(L+R).rank()
    assert removed>0

    H = nx.Graph()
    Q = [0,1,2,3]
    sites = [{4,5,6},{7,8,9}]
    for i,S in enumerate(sites):
        nx.add_cycle(H,sorted(S))
        H.add_edges_from(zip(sorted(S),[i+2,0,1]))
    assert len(width_basis(H,Q,sites,[2,3],cuts=True))==1
    print('Passed cyclic tensor, 26 signed product comparisons, basis test.',
          removed,'arcs removed')


if __name__ == '__main__':
    check()

