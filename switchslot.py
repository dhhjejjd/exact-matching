"""Exact small-instance verifier. Requires slotpivot.py and NetworkX.
The mixed minor routine enumerates path matchings, only for testing.
"""
from collections import Counter
from itertools import product, combinations
from random import Random
import networkx as nx
from slotpivot import pm, oracle, brute

stats = Counter()


def slots(G,D,F):
    # F[i,j] contains forbidden ordered pairs, both directions supplied.
    t = len(D)
    if not t:
        return {} if pm(G) else None
    if not F:
        H = G.copy()
        for i,X in D.items():
            H.add_node(('s',i))
            H.add_edges_from((('s',i),x) for x in X)
        M = nx.max_weight_matching(H,maxcardinality=True)
        if len(M)*2!=len(H):
            return None
        m = dict(M)|{b:a for a,b in M}
        return {i:m['s',i] for i in D}
    D = {i:set(X) for i,X in D.items()}
    H = G.copy()
    U = set(range(max(G,default=-1)+1,max(G,default=-1)+1+t))
    H.add_nodes_from(U)
    H.add_edges_from(product(U,G))
    if not pm(H):
        return None
    basis = oracle(H)
    a = min(i for i,j in F)

    def fix(i,x):
        V = {j:{y for y in Y if x!=y and (x,y) not in F.get((i,j),())}
             for j,Y in D.items() if j!=i}
        E = {e:f for e,f in F.items() if i not in e}
        z = slots(G.subgraph(set(G)-{x}).copy(),V,E)
        return None if z is None else z|{i:x}

    def extend(b,z):
        T = set(z.values())
        for x,y in product(D[a]-T,D[b]-T):
            if x==y:
                continue
            w = z|{a:x,b:y}
            if all((w[i],w[j]) not in bad for (i,j),bad in F.items()):
                if pm(G.subgraph(set(G)-set(w.values()))):
                    return w
        return None

    partner = dict(F.keys())
    c = partner[a]
    cols = set(U)
    tests = []
    for b in D:
        if b==a:
            continue
        V = {i:set(X) for i,X in D.items() if i not in (a,b)}
        E = {e:f for e,f in F.items() if a not in e and b not in e}
        W = []

        def masks(i):
            j = partner.get(i)
            groups = {}
            for x in D[i]:
                mask = frozenset(l for l,z in enumerate(W)
                                 if j not in V or (x,z[j]) not in F[i,j])
                groups.setdefault(mask,set()).add(x)
            return groups

        def new_context():
            for (I,X),(J,Y) in product(masks(a).items(),masks(b).items()):
                if I&J:
                    continue
                L = dict(V)
                for i,Z in ((a,X),(b,Y)):
                    j = partner.get(i)
                    if j in V:
                        L[j] = {v for v in V[j] if any((x,v) not in F[i,j] for x in Z)}
                if b==c and not any((x,y) not in F[a,b] for x,y in product(X,Y)):
                    continue
                z = slots(G,L,E)
                if z is not None:
                    return z
            return None

        while True:
            z = new_context()
            if z is None:
                break
            w = extend(b,z)
            if w is not None:
                stats['extension'] += 1
                return w
            W.append(z)
            stats['contexts'] += 1
            stats['longest'] = max(stats['longest'],len(W))
            cols.update(z.values())
            if c in V:
                tests.append(z[c])
    cells = {}
    for x in D[a]:
        sig = tuple((x,y) in F[a,c] for y in tests)
        cells.setdefault(sig,set()).add(x)
    for X in cells.values():
        S = set()
        while True:
            for y in D[c]:
                A = {x for x in X if (x,y) not in F[a,c]}
                I,_ = basis(S&A,cols)
                J,_ = basis(A,cols)
                if len(I)<len(J):
                    x = next(x for x in J if len(basis(I|{x},cols)[0])>len(I))
                    S.add(x)
                    break
            else:
                break
        for x in S:
            stats['fix'] += 1
            w = fix(a,x)
            if w is not None:
                return w
    return None


def blocks(P,B,h):
    G = nx.Graph()
    G.add_nodes_from(P)
    for (u,v),(x,y) in combinations(P,2):
        if B.has_edge(u,y) and B.has_edge(x,v):
            G.add_edge((u,v),(x,y))
    Z = set()
    while True:
        g = len(Z)+2*h*h+h
        K = 2*g*g
        parts = list(nx.connected_components(G))
        assert len(parts)<=h
        for A in parts:
            H = G.subgraph(A).copy()
            if 2*H.size()==len(A)*(len(A)-1):
                continue
            cut = nx.minimum_node_cut(H)
            if len(cut)<=K:
                Z.update(cut)
                G.remove_nodes_from(cut)
                break
        else:
            return sorted(Z),parts,K


def move(R,B,P,target,Z,parts,K):
    n = len(R)
    for keep in product((False,True),repeat=len(Z)):
        frozen = [e for e,b in zip(Z,keep) if b]
        for lose in product(*(range(min(len(A),K)+1) for A in parts)):
            rem = len(Z)-len(frozen)+sum(lose)
            fresh = target-len(P)+rem
            if rem>K or not 0<=fresh<=K:
                continue
            H = R.copy()
            H.remove_nodes_from(v for e in frozen for v in e)
            original = set(H)
            groups = {}
            label = n
            for j,A in enumerate(parts):
                for side in (0,1):
                    for _ in range(len(A)-lose[j]):
                        groups[label] = (j,side)
                        H.add_edges_from((label,e[side]) for e in A)
                        label += 1
            bad = {(u,v) for u,v in product(original,repeat=2) if not B.has_edge(u,v)}
            D = {i:original for i in range(2*fresh)}
            z = slots(H,D,{(i,i^1):bad for i in D})
            if z is None:
                continue
            H.remove_nodes_from(z.values())
            M = nx.max_weight_matching(H,maxcardinality=True)
            mates = dict(M)|{b:a for a,b in M}
            assert len(mates)==len(H)
            red = [(x,y) for x,y in M if x<n and y<n]
            blue = frozen+[(z[i],z[i+1]) for i in range(0,2*fresh,2)]
            for j in range(len(parts)):
                X,Y = [{mates[v] for v,tag in groups.items() if tag==(j,i)}
                       for i in (0,1)]
                G = nx.Graph()
                G.add_edges_from((x,y) for x,y in product(X,Y) if B.has_edge(x,y))
                A = nx.max_weight_matching(G,maxcardinality=True)
                assert len(A)==len(X)
                blue.extend(A)
            return red,blue
    return None


def exact(R,B,k,h):
    # h bounds the independence number of every mutual switch graph.
    if 2*k==len(R):
        W = nx.max_weight_matching(B,maxcardinality=True)
        return ([],list(W)) if len(W)==k else None
    M = nx.max_weight_matching(nx.compose(R,B),maxcardinality=True)
    if len(M)*2!=len(R):
        return None
    P = [e for e in M if B.has_edge(*e)]
    red = [e for e in M if not B.has_edge(*e)]
    while len(P)!=k:
        Z,parts,K = blocks(P,B,h)
        step = 1 if len(P)<k else -1
        for v in range(k,len(P),-step):
            w = move(R,B,P,v,Z,parts,K)
            if w is not None:
                red,P = w
                break
        else:
            return None
    return red,P


def direct(R,B,S):
    if not S:
        return {0}
    u = min(S)
    return {i+b for b,G in enumerate((R,B)) for v in S&set(G[u])
            for i in direct(R,B,S-{u,v})}


if __name__=='__main__':
    rng = Random(388)
    for i in range(45):
        n = 6
        R,B = nx.empty_graph(n),nx.empty_graph(n)
        for e in combinations(range(n),2):
            r = rng.random()
            if r<.72:
                (B if r<.34 else R).add_edge(*e)
        good = direct(R,B,set(range(n)))
        for k in range(4):
            w = exact(R,B,k,n//2)
            assert (w is not None)==(k in good)
            if w is not None:
                assert len(w[1])==k
                assert sorted(v for A in w for e in A for v in e)==list(range(n))
                assert all(G.has_edge(*e) for G,A in zip((R,B),w) for e in A)
    print('180 target comparisons',stats)
    for trial in range(45):
        G = nx.empty_graph(8)
        G.add_edges_from(e for e in combinations(range(8),2) if rng.random()<.27)
        D = {i:set(rng.sample(range(8),4)) for i in range(4)}
        F = {}
        for i in (0,2):
            A,C = sorted(D[i]),sorted(D[i+1])
            ok = set(zip(A,C)) if trial%2 else {
                pair for pair in product(A,C) if rng.random()<.48}
            bad = set(product(A,C))-ok
            F[i,i+1] = bad
            F[i+1,i] = {(v,u) for u,v in bad}
        z = slots(G,D,F)
        assert (z is not None)==brute(G,D,F)
        if z is not None:
            assert len(set(z.values()))==4 and pm(G.subgraph(set(G)-set(z.values())))
            assert all(z[i] in D[i] for i in D)
            assert all((z[i],z[j]) not in bad for (i,j),bad in F.items())
    print('45 paired-slot comparisons',stats)
    # Star of cliques: split the contact pair. Separately exercise
    # a genuinely restricted move, with an unmatched-index repair.
    R,B = nx.empty_graph(14),nx.empty_graph(14)
    P = [(i,i+7) for i in range(7)]
    for A in ({0,1,2,3},{0,4,5,6}):
        B.add_edges_from((i,j+7) for i,j in product(A,A))
    Z,parts,K = blocks(P,B,2)
    assert Z==[P[0]] and len(parts)==2
    R.add_edge(1,9)
    w = move(R,B,P,6,Z,parts,1)
    assert w is not None and len(w[1])==6 and len(w[0])==1
    print('separator and balanced repair passed')

