"""Deterministic two-layer rank with at most one balance relation.
Compressed networks and independent checks from strands.py.
"""
from collections import Counter
from itertools import combinations
from random import Random
import networkx as nx
from sympy import Matrix


def match(rows,cols,edges):
    if len(rows)!=len(cols):
        return None
    G = nx.Graph()
    G.add_nodes_from((0,r) for r in rows)
    G.add_nodes_from((1,c) for c in cols)
    G.add_edges_from(((0,r),(1,c)) for r,c in edges)
    M = nx.bipartite.maximum_matching(G,top_nodes={(0,r) for r in rows})
    if len(M)!=2*len(rows):
        return None
    return {r:M[0,r][1] for r in rows}


def allowed(M,edges):
    inv = {c:r for r,c in M.items()}
    H = nx.DiGraph()
    H.add_nodes_from(M)
    H.add_edges_from((r,inv[c]) for r,c in edges)
    who = {u:k for k,S in enumerate(nx.strongly_connected_components(H)) for u in S}
    blocks = {}
    for r,c in edges:
        if who[r]==who[inv[c]]:
            blocks.setdefault(who[r],set()).add((r,c))
    return [frozenset(S) for S in blocks.values()]


def restricted(edges,D):
    return {(r,c) for r,c in edges if r not in D or D[r]==c}


def parity(seq):
    return (-1)**sum(x>y for x,y in combinations(seq,2))


def signature(rows,cols,edges,slots):
    # Expand at forced slot edges. Order the other components by
    # their physical IDs within one layer, keeping row/column sign.
    fixed = sorted(slots)
    rlist = fixed.copy()
    clist = [slots[r] for r in fixed]
    R,C = rows-set(fixed),cols-set(clist)
    E = {(r,c) for r,c in edges if r in R and c in C}
    M = match(R,C,E)
    assert M is not None
    factors = []
    for block in allowed(M,E):
        rlist.extend(sorted({r for r,c in block}))
        clist.extend(sorted({c for r,c in block}))
        assert all(r[2]==c[2] for r,c in block)
        factors.append(tuple(sorted((r[1],c[1]) for r,c in block)))
    return tuple(sorted(factors)),parity(rlist)*parity(clist)


def balance(types):
    slots = sorted({x for t in types for x in t})
    gaps = sorted({b-a for a,b in types})
    if not types:
        return []
    A = Matrix([[int(b==x)-int(a==x) for a,b in types] for x in slots]+
               [[int(b-a==g) for a,b in types] for g in gaps])
    return A.nullspace()


def decide(gaps,entries,arcs,outputs,slots=None,trace=None):
    """Full row independence of the selected exit path polynomials.
    Optional slots restricts the allowed delay coordinates.
    """
    def answer(value,reason):
        if trace is not None:
            trace[reason] += 1
        return value
    types = sorted({(a,a+gaps[v]) for v,a in entries})
    ns = balance(types)
    if len(ns)>1:
        raise ValueError('more than one balance relation')
    if len(set(outputs))!=len(outputs):
        return False
    if slots is None:
        slots = {a for pair in types for a in pair}
    if len(slots)<len(outputs):
        return answer(False,'size')
    tid = {t:len(gaps)+k for k,t in enumerate(types)}
    S = {(0,a) for a in slots}
    nodes = {(1,i,h) for i in range(len(gaps)+len(types)) for h in (0,1)}
    R = S|(nodes-{(1,v,h) for v,h in outputs})
    dummy = {(2,i) for i in range(len(slots)-len(outputs))}
    C = nodes|dummy
    E = {(r,r) for r in nodes&R}|{(s,c) for s in S for c in dummy}
    for i,j in arcs:
        assert gaps[i]==gaps[j]
        for h in (0,1):
            if (1,i,h) in R:
                E.add(((1,i,h),(1,j,h)))
    for v,a in entries:
        t = (a,a+gaps[v])
        for h in (0,1):
            E.add(((1,tid[t],h),(1,v,h)))
            if t[h] in slots:
                E.add(((0,t[h]),(1,tid[t],h)))
    M = match(R,C,E)
    if M is None:
        return answer(False,'no linkage')
    if not ns:
        return answer(True,'nullity zero')
    w = ns[0]
    # SymPy's free coordinate is one.
    if any(t not in (-1,0,1) for t in w):
        return answer(True,'nonternary')
    A,B = {},{}
    for t,z in zip(types,w):
        if not z:
            continue
        for D,h in [(A,1 if z<0 else 0),(B,1 if z>0 else 0)]:
            r = (0,t[h])
            if r not in S or r in D:
                return answer(True,'invalid pattern')
            D[r] = (1,tid[t],h)
    X = set(A)
    assert X==set(B)
    blocks = allowed(M,E)
    if any(r in X and c not in (A[r],B[r]) for block in blocks for r,c in block):
        return answer(True,'other entry')
    for r in X:
        for s in X-{r}:
            if match(R,C,restricted(E,{r:A[r],s:B[s]})) is not None:
                return answer(True,'mixed')
    EA,EB = restricted(E,A),restricted(E,B)
    MA,MB = match(R,C,EA),match(R,C,EB)
    if MA is None or MB is None:
        return answer(True,'one phase')
    def markers(M,E):
        return {b for b in allowed(M,E) if any(r in S-X for r,c in b)}
    if markers(MA,EA)!=markers(MB,EB):
        return answer(True,'marker')
    ordinary = {r:MA[r] for r in S-X}
    fa,sa = signature(R,C,E,ordinary|A)
    fb,sb = signature(R,C,E,ordinary|B)
    ok = fa!=fb or sa==sb
    return answer(ok,'survives' if ok else 'cancels')


def basis(gaps,entries,arcs,outputs):
    keep = []
    for u in outputs:
        if decide(gaps,entries,arcs,keep+[u]):
            keep.append(u)
    return keep


if __name__=='__main__':
    from strands import check
    trace = Counter()
    rng = Random(67)
    def verify(gaps,entries,arcs,outputs):
        got = decide(gaps,entries,arcs,outputs,trace=trace)
        ref = check(gaps,entries,arcs,outputs,Counter())
        assert got==ref,(gaps,entries,arcs,outputs,got,ref)
        return got
    for trial in range(230):
        gaps = [1,1,2,2]
        arcs = [(i,i+1) for i in (0,2) if rng.randrange(2)]
        entries = []
        for i,a in [(0,0),(0,2),(2,0),(2,1)]:
            entries.append((i+rng.randrange(2),a))
            if rng.randrange(3)==0:
                entries.append((i+rng.randrange(2),a))
        if trial%3==0:
            entries.append((rng.randrange(4),4))
        outputs = rng.sample([(v,h) for v in range(4) for h in (0,1)],4)
        verify(gaps,entries,arcs,outputs)
    core = [1,2],[(0,0),(0,2),(1,0),(1,1)],[]
    outputs = [(v,h) for v in (0,1) for h in (0,1)]
    assert not verify(*core,outputs)
    assert len(basis(*core,outputs))==3
    assert verify([1,2,4],[(0,0),(0,6),(1,1),(1,4),(2,3),(2,0)],
                  [],[(v,h) for v in range(3) for h in (0,1)])
    g = [1,1,2,2,10,11,12,13]
    e = [(v,a) for v in (0,1) for a in (0,2,4,9)]
    e += [(2,0),(2,1),(3,4),(3,9)]+list(zip(range(4,8),[5,6,10,11]))
    o = [(0,0),(1,0),(0,1),(2,0),(2,1),(3,0)]+[(v,0) for v in range(4,8)]
    assert verify(g,e,[],o) and trace['marker']
    for _ in range(40):
        # Keep the four exceptional types. Vary internal access and
        # extra assignments at slots unrelated to the balance relation.
        smaller = [edge for edge in e if edge[0]>=2 or rng.randrange(3)]
        if len(balance(sorted({(a,a+g[v]) for v,a in smaller})))<=1:
            verify(g,smaller,[(0,1)] if rng.randrange(2) else [],o)
    print(trace)

