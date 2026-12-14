"""Blue patch solver. Python 3.10+, NetworkX 3.x.
Original vertices are integers. A patch is (left,right,oriented blue pairs).
"""
from itertools import combinations,product
from random import Random
import networkx as nx


def matching(nodes,edges):
    G = nx.Graph()
    G.add_nodes_from(nodes)
    G.add_edges_from(edges)
    M = nx.max_weight_matching(G,maxcardinality=True)
    return M if len(M)*2==len(nodes) else None


def small_sets(S,d):
    for k in range(1,min(len(S),d-1)+1):
        for T in combinations(S,k):
            yield frozenset(T)


def exceptions(L,A,E,d):
    N = {v:{w for w in A if (v,w) in E} for v in L}
    J,seen = set(),set()
    while True:
        for T in small_sets(L-J,d):
            fresh = set.union(*(N[v] for v in T))-seen
            if len(fresh)<len(T):
                J.update(T)
                seen.update(fresh)
                assert len(J)<d
                break
        else:
            return J


def validate(P,d):
    L,R,E = P
    assert d>=1 and all(a in L and b in R and a!=b for a,b in E)
    for S in combinations(L,d):
        assert len(R-{v for u,v in E if u in S})<d or len(R)<d


def templates(P,d,t):
    L,R,E = P
    rev = {(b,a) for a,b in E}
    a = min(t,max(0,3*d-4))
    for x,y in product(combinations(L,a),combinations(R,a)):
        A,B = set(x),set(y)
        used = A|B
        if len(used)!=2*a or matching(used,[(u,v) for u,v in E if u in A and v in B]) is None:
            continue
        if t==a:
            yield (A,A),(B,B)
            continue
        J,K = exceptions(L,B,E,d),exceptions(R,A,rev,d)
        extra = [e for e in E if (e[0] in J or e[1] in K) and used.isdisjoint(e)]
        for q in range(min(t-a,len(J)+len(K))+1):
            for more in combinations(extra,q):
                if len({x for e in more for x in e})!=2*q:
                    continue
                X,Y = A|{u for u,v in more},B|{v for u,v in more}
                yield (X,(L-J)|X),(Y,(R-K)|Y)


def solve(n,red,patches,d,k):
    """Return (red pairs,blue pairs) or None. k is the requested red count."""
    for P in patches:
        validate(P,d)
    if n%2 or not 0<=k<=n//2:
        return None
    for sizes in product(range(n//2-k+1),repeat=len(patches)):
        if sum(sizes)!=n//2-k:
            continue
        tables = [list(templates(P,d,t)) for P,t in zip(patches,sizes)]
        for specs in product(*tables):
            force = [(v,(i,j)) for i,row in enumerate(specs)
                     for j,(F,U) in enumerate(row) for v in F]
            owner = dict(force)
            if len(owner)!=len(force):
                continue
            edges = [(u,v) for u,v in red if u not in owner and v not in owner]
            slots = {}
            for i,row in enumerate(specs):
                for j,(F,U) in enumerate(row):
                    for _ in range(sizes[i]):
                        z = n+len(slots)
                        slots[z] = i,j
                        edges.extend((v,z) for v in U if owner.get(v,(i,j))==(i,j))
            M = matching(range(n+len(slots)),edges)
            if M is None:
                continue
            mates = {a:b for e in M for a,b in (e,e[::-1])}
            chosen = {(min(u,v),max(u,v)) for u,v in M if max(u,v)<n}
            blue = set()
            for i,(_,_,E) in enumerate(patches):
                X,Y = ({mates[z] for z,s in slots.items() if s==(i,j)} for j in (0,1))
                W = matching(X|Y,[(u,v) for u,v in E if u in X and v in Y])
                assert W is not None
                blue.update((min(u,v),max(u,v)) for u,v in W)
            assert len(chosen)==k and sorted(x for e in chosen|blue for x in e)==list(range(n))
            return chosen,blue
    return None


def brute(S,red,blue):
    if not S:
        yield 0
        return
    a = min(S)
    for b in S-{a}:
        for c,E in enumerate((blue,red)):
            if (a,b) in E:
                for w in brute(S-{a,b},red,blue):
                    yield c+w


def audit():
    rng = Random(41)
    # Check equivalence on every selected pair of shores, including failures.
    checks = 0
    for d,r,t in [(2,5,3),(3,8,6)]:
        L,R = set(range(r)),set(range(r,2*r))
        # Row zero has a unique neighbor. Some balanced selections fail Hall.
        E = set(product(L,R))-{(0,r+j) for j in range(r-1)}-{(1,2*r-1)}
        validate((L,R,E),d)
        covered = set()
        for (A,U),(B,V) in templates((L,R,E),d,t):
            for x in combinations(U-A,t-len(A)):
                for y in combinations(V-B,t-len(B)):
                    covered.add((frozenset(A.union(x)),frozenset(B.union(y))))
        assert 0<len(covered)<len(list(combinations(L,t)))**2
        for x,y in product(combinations(L,t),combinations(R,t)):
            possible = matching(x+y,[(u,v) for u,v in E if u in x and v in y]) is not None
            assert possible==((frozenset(x),frozenset(y)) in covered)
            checks+=1
    print('shore tests',checks,flush=True)
    for i in range(40):
        n = 8
        P = []
        for _ in range(2):
            order = rng.sample(range(n),6)
            L,R = set(order[:3]),set(order[3:])
            E = set(product(L,R))-{(order[0],order[3]),(order[0],order[4])}
            P.append((L,R,E))
        blue = {tuple(sorted(e)) for _,_,E in P for e in E}
        red = {e for e in combinations(range(n),2) if e not in blue and rng.random()<.4}
        goal = set(brute(set(range(n)),red,blue))
        for k in range(n//2+1):
            out = solve(n,red,P,2,k)
            assert (out is not None)==(k in goal)
            if out is not None:
                assert out[0]<=red and out[1]<=blue
    print('overlapping patches OK')
    # Either side may contain an original vertex, but it cannot be selected twice.
    S = set(range(6))
    E = {(a,b) for a,b in product(S,S) if a!=b}
    assert solve(6,set(),[(S,S,E)],2,0) is not None
    assert solve(6,set(),[(S,S,E)],2,1) is None
    assert solve(6,set(),[({0,1,2},{3,4,5},set(product(range(3),range(3,6))))],1,0)
    print('overlapping sides and complete rectangle OK')


if __name__=='__main__':
    audit()

