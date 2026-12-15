"""General rectangular flag divisors. Small-instance checks for rectflag.md."""
from functools import lru_cache
from itertools import combinations
from random import Random
import networkx as nx
from flag import lines, parallel
from hankel import components
from pencil import certified_factor, pm
from tall import leading


def sources(G,R,T,C,trace):
    R,T,C = map(frozenset,(R,T,C))
    @lru_cache(None)
    def rank(S,U):
        arcs = [(i,j) for i in S for j in G[i] if j in U]
        return certified_factor(G,arcs,[1]*len(arcs))

    def extend(S,U,H):
        for u in sorted(H-S):
            if rank(S|{u},U)>len(S):
                S = S|{u}
        return S
    if not C<=T or rank(R,C)!=len(C) or rank(R,T)!=len(R):
        raise ValueError('infeasible flag')
    B = extend(C,R,T)
    @lru_cache(None)
    def square(S):
        if not S<=R&T:
            return False
        arcs = [(i,j) for i in R for j in G[i] if j in T]
        b = len(R)+1
        profit = [b*(1+int(j in C))+int((i in S)!=(j in S)) for i,j in arcs]
        return certified_factor(G,arcs,profit)==b*(len(R)+len(C))

    def side(A,H,i,j,short=False,offset=0):
        P = frozenset((i,j))
        D = A-P
        q = len(H)-rank(D,H)
        if q!=1:
            return q,None,None
        U = frozenset(k for k in H if rank(D,H-{k})==len(H)-1)
        if not U&P:
            return 0,None,None
        if not P<=U:
            u = next(iter(U&P))
            if u in A and rank(D|{u},H)==len(H):
                return 0,None,None
            return 'axis',u,U
        if short:
            return 'both',None,U
        K = U&D
        k = rank(K,U)
        if rank(K|P,U-P)!=k:
            return 0,None,None
        I = extend(frozenset(),U,K)
        if 2+rank(K,U-P)-k==1:
            W = G.subgraph(U).copy()
            d = len(U)-2*len(nx.max_weight_matching(W,maxcardinality=True))
            for a in range(d):
                v = max(G)+1+offset+a
                W.add_node(v)
                for t in U-I:
                    W.add_edge(t,v)
            assert pm(W)
            return 'line',next(lines(W,set(W)-I,i,j)),U
        I = extend(I|P,U,U)
        S = next(s for s in components(G,I) if i in s)
        assert j in S
        return 'plane',S,U

    def sharing(S,A,H,U):
        if S<=U:
            trace.add('internal')
            return False
        s = min(S-U)
        t = next(k for k in G[s] if k in S and pm(G.subgraph(S-{s,k})))
        if t not in U:
            trace.add('outside')
            return False
        kind,val,_ = side(A,H,s,t,True)
        trace.add(('transfer',kind))
        return kind==2 or (kind=='axis' and val==t)

    def choose(i,j):
        if not {i,j}<=R&T:
            return 'M' if (i in R and j in T or j in R and i in T) and (
                # At most one occurrence. Test rank after stripping its row.
                single(i,j) if i in R and j in T else single(j,i)) else 'zero'
        a,u,U = side(T,R,i,j)
        b,v,V = side(R,C,i,j,offset=len(G))
        if a==2 or b==2:
            return 'M'
        if not a:
            return 'b'
        if not b:
            return 'a'
        trace.add((a,b))
        if 'axis' in (a,b):
            same = a==b and u==v
        elif a==b=='line':
            same = parallel(u,v)
        else:
            if a==b=='plane':
                shared,S = u==v,u
            elif a=='plane':
                shared,S = sharing(u,R,C,V),u
            else:
                shared,S = sharing(v,T,R,U),v
            same = not shared or square(S)
        return 'M' if same else 'a'

    def single(i,j):
        # Only cell (i,j) in the full row matrix involves this variable.
        # A nonunit on either side suffices by degree one.
        for A,H,k,l in [(T,R,j,i),(R,C,i,j)]:
            if l in H and rank(A-{k},H)<len(H) and rank(A-{k},H-{l})==len(H)-1:
                return True
        return False
    return B,{e:choose(*e) for e in sorted(tuple(sorted(e)) for e in G.edges)}


def initial(G,R,T,C,cost,trace):
    B,src = sources(G,R,T,C,trace)
    blocks = {'M':(R,B),'a':(T,R),'b':(R,C)}
    vec = {s:leading(G,*blocks[s],cost) for s in set(src.values())-{'zero'}}
    vec['zero'] = dict.fromkeys(src,0)
    return tuple(vec[src[e]][e] for e in src)


def solve(G,X,J,p,adj,subset=None):
    """Shifted degree one. Tiny-instance basis profiles from shiftone.best."""
    from shiftone import chain,sweep
    V = set(G)
    R,C = V-J,V-X
    lo = min(a for a,b in adj.values())
    hi = max(b for a,b in adj.values())
    profiles = []
    for j in set(p.values()):
        S = {x for x in X if p[x]==j}
        if subset is not None:
            S &= subset
        if not S:
            continue
        a = max(len(S&I) for I,t in adj.items() if t[0]==lo)
        b = max(len(S&I) for I,t in adj.items() if t[1]==hi)
        h = sweep(G,S,J,p)
        I = S&max(adj,key=lambda U:len(S&U))
        bases = [t for U,t in adj.items() if I<=U]
        d = max(t[1] for t in bases)-min(t[0] for t in bases)
        E = sorted(tuple(sorted(e)) for e in G.edges)
        for sign in (1,-1):
            cost = {e:sign*G.edges[e]['red'] for e in E}
            m = initial(G,R,V-I,C,cost,set())
            d += sum(cost[e]*k for e,k in zip(E,m))
        assert d in (0,1)
        profiles.append((j,h,len(I)-1+d,a,b))
    return chain(profiles)


def direct(G,R,T,C):
    from sympy.polys.rings import ring
    from sympy import ZZ
    E = sorted(tuple(sorted(e)) for e in G.edges)
    P,*variables = ring(','.join('x'+str(i) for i in range(len(E))),ZZ)
    M = {}
    for (i,j),x in zip(E,variables):
        M[i,j],M[j,i] = x,-x
    rows = sorted(R)
    @lru_cache(None)
    def det(cols):
        if not cols:
            return P.one
        i = rows[-len(cols)]
        return sum(((-1)**k*M[i,j]*det(cols[:k]+cols[k+1:])
                    for k,j in enumerate(cols) if (i,j) in M),P.zero)
    g = P.zero
    for S in combinations(sorted(T-C),len(R)-len(C)):
        g = g.gcd(det(tuple(sorted(C|set(S)))))
    return g


if __name__=='__main__':
    rng = Random(386)
    seen = set()
    total = 0
    def check(G,R,T,C):
        global total
        g = direct(G,R,T,C)
        if not g:
            return
        E = sorted(tuple(sorted(e)) for e in G.edges)
        w = {e:rng.randrange(-2,3) for e in E}
        for s in (1,-1):
            cost = {e:s*w[e] for e in E}
            got = initial(G,R,T,C,cost,seen)
            ref = min(g,key=lambda m:(sum(cost[e]*k for e,k in zip(E,m)),m[::-1]))
            assert got==ref,(E,R,T,C,w,g,got,ref)
            total += 1

    for _ in range(100):
        G = nx.gnm_random_graph(7,rng.randrange(7,12),seed=rng)
        T = set(rng.sample(range(7),rng.randrange(4,8)))
        R = set(rng.sample(range(7),rng.randrange(3,len(T)+1)))
        C = set(rng.sample(sorted(T),rng.randrange(1,len(R)+1)))
        check(G,R,T,C)
    for more in [[],[(2,5)],[(0,5)],[(3,4)]]:
        G = nx.complete_graph(4)
        G.add_edges_from([(0,4),(1,4),(3,5),(4,6)]+more)
        R,T,C = set(range(5)),{0,1,2,3,5,6},set(range(4))
        check(G,R,T,C)
        check(G,T,R|{5,6},C)
    G = nx.complete_graph(4)
    G.add_edges_from([(0,4),(1,4),(2,5),(4,5)])
    check(G,set(range(5)),set(G),set(range(4)))
    assert {'internal',('transfer','axis')}<=seen
    print('signed checks',total,seen)
    from shiftone import best
    from flag import primitive
    from pencil import symbolic
    from divisor import arc_cost
    cases = 0
    for _ in range(100):
        G = nx.cycle_graph(6)
        G.add_edges_from(rng.sample(list(nx.non_edges(G)),3))
        for e in G.edges:
            G.edges[e]['red'] = rng.randrange(2)
        X = set(rng.sample(range(6),4))
        J = set(rng.sample(range(6),2))
        if J<=X or arc_cost(G,set(G)-J,set(G)-X,1,{}) is None:
            continue
        p,adj = best(G,X,J)
        if primitive(G,X,J,shift=p)!=1:
            continue
        for S in [X,X-{min(X)}]:
            assert solve(G,X,J,p,adj,S)==symbolic(G,J,set(G)-S)
        cases += 1
        if cases==5:
            break
    print('nonnested shifted-one examples',cases)
    assert cases

