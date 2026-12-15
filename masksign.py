"""Adaptive integer signs and counts. Python 3.10+, NetworkX.
Simple graphs, vertices 0..n-1, edge tuples (smaller,larger,red_bit).
"""
from collections import defaultdict
from itertools import combinations
from random import Random
import networkx as nx


def vertices(edge):
    i,j,_ = edge
    return (1<<i)|(1<<j)


def sign(a,b):
    return (-1)**sum((b% (1<<i)).bit_count() for i in range(a.bit_length()) if a>>i&1)


def masks(n,edges,S,B,witnesses=None,limit=None):
    """For each attainable mask return the minimum complementary cost."""
    ans = {}
    def visit(k,a):
        if limit is not None and len(ans)>=limit:
            return
        G = nx.Graph()
        G.add_nodes_from(range(n))
        for h,(i,j,c) in enumerate(edges):
            if any(v<k and bool(a>>v&1)!=(h in S) for v in (i,j)):
                continue
            G.add_edge(i,j,weight=-c)
        M = nx.max_weight_matching(G,maxcardinality=True)
        if len(M)*2!=n or -sum(G[i][j]['weight'] for i,j in M)>B:
            return
        if k<n:
            visit(k+1,a)
            visit(k+1,a|(1<<k))
        else:
            ans[a] = sum(c for h,(i,j,c) in enumerate(edges)
                         if h not in S and ((i,j) in M or (j,i) in M))
            if witnesses is not None:
                witnesses[a] = frozenset(h for h,(i,j,_) in enumerate(edges)
                                         if (i,j) in M or (j,i) in M)
    visit(0,0)
    return ans


def tags(polys,n):
    # Polynomials given by exponent tuples. Specialize one tag at a time.
    choices = []
    for _ in range(n+1):
        limit = 1+sum(max(e[0] for e in p) for p in polys.values())
        for x in range(1,limit+1):
            new = {}
            for k,p in polys.items():
                q = defaultdict(int)
                for e,c in p.items():
                    q[e[1:]] += c*x**e[0]
                new[k] = {e:c for e,c in q.items() if c}
                if not new[k]:
                    break
            else:
                choices.append(x)
                polys = new
                break
        else:
            raise AssertionError('no specialization')
    return choices,{k:p[()] for k,p in polys.items()}


def solve(n,edges,B,tree=None):
    assert n>0 and len({(i,j) for i,j,c in edges})==len(edges)
    assert all(0<=i<j<n and c in (0,1) for i,j,c in edges)
    if not edges:
        return {},[],{}
    def split(a,b):
        c = (a+b)//2
        return a if a+1==b else (split(a,c),split(c,b))
    if tree is None:
        tree = split(0,len(edges))
    ids = {}
    def build(t):
        ids[t] = {t} if isinstance(t,int) else build(t[0])|build(t[1])
        if not isinstance(t,int):
            assert not ids[t[0]]&ids[t[1]]
        return ids[t]
    all_edges = build(tree)
    assert all_edges==set(range(len(edges)))
    limits = {t:masks(n,edges,S,B) for t,S in ids.items()}
    tables = {}
    weights = [1]*len(edges)

    def run(t,adapt):
        if isinstance(t,int):
            e = edges[t]
            table = {k:(1,value) for k,value in [((0,0),1),((vertices(e),e[2]),weights[t])]
                     if k[0] in limits[t] and k[1]+limits[t][k[0]]<=B}
        else:
            left,right = t
            L,R = run(left,adapt),run(right,adapt)
            counts = defaultdict(int)
            polys = defaultdict(dict)
            for (a,i),(p,u) in L.items():
                for (b,j),(q,v) in R.items():
                    if a&b or a|b not in limits[t] or i+j+limits[t][a|b]>B:
                        continue
                    key = (a|b,i+j)
                    counts[key] += p*q
                    exp = (i,)+tuple((a>>h)&1 for h in range(n))
                    polys[key][exp] = sign(a,b)*u*v
            if adapt:
                vals,coeff = tags(polys,n)
                for h in ids[left]:
                    i,j,c = edges[h]
                    weights[h] *= vals[0]**c*vals[1+i]*vals[1+j]
            else:
                coeff = {k:sum(p.values()) for k,p in polys.items()}
            table = {k:(counts[k],coeff[k]) for k in counts}
        tables[t] = table
        return table

    run(tree,True)
    # Reduce all entries while preserving every node's nonzeros.
    # Evaluate at 0 and 1 to find forbidden integers by linearity.
    for h in range(len(edges)):
        weights[h] = 0
        run(tree,False)
        base = tables.copy()
        weights[h] = 1
        run(tree,False)
        bad = set()
        for t,T in tables.items():
            if h not in ids[t]:
                continue
            for k,(_,y) in T.items():
                x = base[t][k][1]
                if y!=x and x%(x-y)==0:
                    bad.add(x//(x-y))
                assert y or x
        while weights[h] in bad:
            weights[h] += 1
    root = run(tree,False)
    assert all(value for T in tables.values() for _,value in T.values())
    return {j:p for (_,j),(p,_) in root.items()},weights,{tuple(sorted(ids[t])):T for t,T in tables.items()}


def sample_tree(n,edges,B):
    """Small-instance version. Exhaustive layout search ONLY for testing."""
    from functools import lru_cache
    from sympy import Matrix,zeros
    m = len(edges)
    E = frozenset(range(m))
    refs = {}
    masks(n,edges,E,B,refs)
    if not refs:
        return None
    base = next(iter(refs.values()))
    sample = [base]
    def vec(M):
        return Matrix([int(i in M)-int(i in base) for i in range(m)])
    def cost(M):
        return sum(edges[i][2] for i in M)
    def mask(M,S):
        return sum(vertices(edges[i]) for i in M&S)
    def augment():
        for M,N in combinations(sample,2):
            G = nx.Graph()
            G.add_edges_from(edges[i][:2] for i in M^N)
            for V in nx.connected_components(G):
                cycle = {i for i in M^N if edges[i][0] in V}
                W = min((M^cycle,N^cycle),key=cost)
                if L.row_join(vec(W)).rank()>L.cols:
                    assert cost(W)<=B
                    return W
        return None
    while True:
        L = zeros(m,0)
        for M in sample[1:]:
            L = L.row_join(vec(M))
        extra = augment()
        if extra is not None:
            sample.append(extra)
            continue

        @lru_cache(None)
        def width(S):
            h = L[list(S),:].rank()+L[list(E-S),:].rank()-L.cols
            assert h<len({mask(M,S) for M in sample})
            return h

        @lru_cache(None)
        def best(S):
            if len(S)==1:
                return width(S),next(iter(S)),[S]
            opt = None
            for size in range(len(S)-1):
                for A in combinations(S-{min(S)},size):
                    X = frozenset(A)|{min(S)}
                    a,u,U = best(X)
                    b,v,V = best(S-X)
                    k = max(width(S),a,b)
                    if opt is None or k<opt[0]:
                        opt = k,(u,v),U+V+[S]
            return opt
        k,tree,cuts = best(E)
        for S in cuts:
            images = zeros(n,0)
            def bits(M):
                a = mask(M,S)
                return Matrix([a>>i&1 for i in range(n)])
            for M in sample[1:]:
                images = images.row_join(bits(M)-bits(base))
            witnesses = {}
            masks(n,edges,S,B,witnesses,2**k+1)
            extra = next((M for M in witnesses.values()
                          if images.row_join(bits(M)-bits(base)).rank()>images.rank()),None)
            if extra is not None:
                assert L.row_join(vec(extra)).rank()>L.cols
                sample.append(extra)
                break
            assert len(witnesses)<=2**k
        else:
            return tree


def verify(n,edges,B,tree=None):
    counts,weights,tables = solve(n,edges,B,tree)
    partial = defaultdict(set)
    def visit(opened,M,cost):
        if cost>B:
            return
        if not opened:
            for S in tables:
                partial[S].add(tuple(h for h in M if h in S))
            return
        i = min(opened)
        for h,(a,b,c) in enumerate(edges):
            if i==a and b in opened:
                visit(opened-{i,b},M+[h],cost+c)
    visit(set(range(n)),[],0)
    for S,T in tables.items():
        ref = defaultdict(lambda:[0,0])
        for M in partial[S]:
            seq = [v for h in M for v in edges[h][:2]]
            val = (-1)**sum(a>b for a,b in combinations(seq,2))
            for h in M:
                val *= weights[h]
            e = ref[sum(1<<v for v in seq),sum(edges[h][2] for h in M)]
            e[0] += 1
            e[1] += val
        assert {k:tuple(v) for k,v in ref.items()}==T
    return counts,weights


if __name__=='__main__':
    rng = Random(184)
    for _ in range(48):
        n = rng.choice([4,6,8])
        edges = [(i,j,rng.randrange(2)) for i,j in combinations(range(n),2) if rng.randrange(2)]
        verify(n,edges,rng.randrange(n//2+1))
    edges = [(0,1,1),(2,3,0),(0,2,1),(1,3,0)]
    c,w = verify(4,edges,1)
    assert c=={1:2} and w[0]*w[1]!=w[2]*w[3]
    for G in [edges,edges+[(0,3,1),(1,2,0)],
              [(0,1,1),(2,3,1),(4,5,0),(0,2,0),(1,3,0),(2,4,1),(3,5,0)]]:
        n = 1+max(j for i,j,c in G)
        verify(n,G,2,sample_tree(n,G,2))
    print('three sampled layout checks passed')
    print('48 graph checks plus cancelling square',c,w)
