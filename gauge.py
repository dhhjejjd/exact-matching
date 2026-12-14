"""Budgeted matching counts. Python 3.10+, NetworkX 3.x.
Vertices 0..n-1. A leaf is an int, an internal node a pair.
Input E maps sorted vertex pairs to red indicators.
"""
from collections import Counter
from itertools import combinations
from math import comb, factorial
from random import Random
import networkx as nx


def pair(a,b):
    return (min(a,b),max(a,b))


def tree(V):
    k = len(V)//2
    return V[0] if len(V)==1 else (tree(V[:k]),tree(V[k:]))


def solve(n,E,T,B):
    V = set(range(n))
    stats = Counter()

    def types(S):
        groups,h = {},{}
        for a in sorted(S):
            row = {b:E[pair(a,b)] for b in sorted(V-S) if pair(a,b) in E}
            h[a] = min(row.values(),default=0)
            key = tuple((b,w-h[a]) for b,w in row.items())
            groups.setdefault(key,[]).append(a)
        return list(groups.values()),h

    def build(candidates,groups,h,done):
        # Each entry carries the number represented and one actual matching.
        pool = {}
        for count,F in candidates:
            free = V-{v for e in F for v in e}
            profile = tuple(sum(v in free for v in C) for C in groups)
            cost = sum(E[e] for e in F)
            key = profile,cost+sum(h[v] for v in free if v in h)
            if key in pool:
                pool[key][0] += count
            else:
                pool[key] = [count,F]
        ans = {}
        for key,(count,F) in pool.items():
            free = V-{v for e in F for v in e}
            G = nx.Graph()
            G.add_nodes_from(free)
            G.add_weighted_edges_from((a,b,w) for (a,b),w in E.items()
                                      if a in free and b in free and (a,b) not in done)
            M = nx.min_weight_matching(G)
            if len(M)*2==len(free) and (sum(E[e] for e in F)
                    +sum(E[pair(a,b)] for a,b in M)<=B):
                ans[key] = count,F
        stats['peak'] = max(stats['peak'],len(ans))
        stats['kept'] += len(ans)
        return ans

    def visit(t):
        if isinstance(t,int):
            C,h = types({t})
            return {t},C,h,set(),build([(1,frozenset())],C,h,set())
        S,C,h,D,A = visit(t[0])
        R,L,g,J,Y = visit(t[1])
        done = D|J
        both,pot = C+L,h|g
        options = ((a*b,F|Z) for a,F in A.values() for b,Z in Y.values())
        tab = build(options,both,pot,done)
        for I in C:
            for K in L:
                if pair(I[0],K[0]) not in E:
                    continue
                block = {pair(i,k) for i in I for k in K}
                assert block<=E.keys()
                assert len({E[pair(i,k)]-h[i]-g[k] for i in I for k in K})==1
                done.update(block)

                def extend(old):
                    for mult,F in old.values():
                        used = {v for e in F for v in e}
                        U = [i for i in I if i not in used]
                        W = [k for k in K if k not in used]
                        for q in range(min(len(U),len(W))+1):
                            ways = comb(len(U),q)*comb(len(W),q)*factorial(q)
                            Z = frozenset(pair(i,k) for i,k in zip(U[:q],W[:q]))
                            yield mult*ways,F|Z
                tab = build(extend(tab),both,pot,done)
        P,b = types(S|R)
        return S|R,P,b,done,build(tab.values(),P,b,done)

    S,C,h,done,tab = visit(T)
    assert S==V and done==E.keys()
    result = {}
    for (profile,cost),(count,F) in tab.items():
        assert not any(profile) and sorted(v for e in F for v in e)==sorted(V)
        assert sum(E[e] for e in F)==cost<=B
        result[cost] = count,F
    return result,stats


def brute(E,S):
    if not S:
        yield 0
        return
    a = min(S)
    for b in S-{a}:
        if (a,b) in E:
            for z in brute(E,S-{a,b}):
                yield E[a,b]+z


def audit():
    rng = Random(9871)
    for n in (2,4,6,8,10):
        for _ in range(18):
            E = {e:rng.randrange(2) for e in combinations(range(n),2) if rng.random()<.73}
            B = rng.randint(0,n//2)
            T = tree(rng.sample(range(n),n))
            ans,_ = solve(n,E,T,B)
            assert {k:v[0] for k,v in ans.items()}==Counter(
                k for k in brute(E,set(range(n))) if k<=B)
    print('90 direct comparisons passed',flush=True)

    for r in (3,4,6):
        h = r//2
        E = {(a,b):int(a<h or (a>=r and b!=a+2*r))
             for a in range(2*r) for b in range(2*r,4*r)}
        T = (tree(list(range(2*r))),tree(list(range(2*r,4*r))))
        ans,stats = solve(4*r,E,T,h+2)
        counts = {k:v[0] for k,v in ans.items()}
        expected = {h+t:comb(r,t)*sum((-1)**i*comb(t,i)*factorial(r+t-i)
                                       for i in range(t+1)) for t in range(3)}
        assert counts==expected
        print(r,counts,stats,flush=True)


if __name__=='__main__':
    audit()

