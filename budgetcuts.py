"""Optional numerical implementation of the parity LP with lazy odd cuts.
Requires NumPy and SciPy in addition to budgetprofile.py's dependencies.
Matching witnesses are checked exactly. Infeasibility uses floating-point
MILP tolerances and is not a proof certificate. Use small coefficients.
"""
from collections import Counter
from fractions import Fraction
from itertools import product, combinations
from math import lcm
from random import Random

import networkx as nx
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from budgetprofile import cheapest, direct, pair, profile, solve, system


def compressed(G,I):
    n,B,S,J = G
    free = [[j for j,T in enumerate(S) if v in T and j not in I] for v in range(n)]
    edges = [(u,v,0) for u,v in B]
    for u,v in combinations(range(n),2):
        if any(pair(i,j) in J for i in free[u] for j in free[v]):
            edges.append((u,v,1))
    for a,i in enumerate(I):
        L,R = n+2*a,n+2*a+1
        edges.extend((u,L,0) for u in S[i])
        edges.extend((R,v,1) for v in range(n) if any(pair(i,j) in J for j in free[v]))
        edges.extend((R,n+2*b+1,1) for b,j in enumerate(I) if a<=b and pair(i,j) in J)
    return edges


def cuts(N,E,x,T):
    H = nx.Graph()
    H.add_nodes_from(range(N))
    for i in range(1,N):
        H.add_edge(0,i,capacity=0.)
    for (u,v,c),w in zip(E,x):
        if u!=v:
            value = H.get_edge_data(u,v,default={}).get('capacity',0.)+max(0.,w)
            H.add_edge(u,v,capacity=value)
    tree = nx.gomory_hu_tree(H)
    for u,v in list(tree.edges):
        tree.remove_edge(u,v)
        U = nx.node_connected_component(tree,u)
        tree.add_edge(u,v)
        if len(T & U)%2:
            row = [int((i in U)!=(j in U)) for i,j,c in E]
            if np.dot(row,x)<1-1e-6:
                yield row


def oracle(G,k,I,coeff,rhs,unequal=False,stats=None):
    stats = Counter() if stats is None else stats
    n,B,S,J = G
    if n%2:
        return None
    if not I:
        P = cheapest(G,[],[])
        if P is not None and sum(profile(P,len(S)))<=2*k and (0==rhs)!=unequal:
            return P
        return None
    E = compressed(G,I)
    h = len(I)
    N = n+2*h
    q = len(E)
    den = lcm(*(Fraction(a).denominator for a in [*coeff,rhs]))
    w = [int(a*den) for a in coeff]
    b = int(rhs*den)
    if max(map(abs,[*w,b]))*(1+n*h)>2**46:
        raise ValueError('use the exact grid checker for large coefficients')
    A = np.zeros((N,q+h))
    cost = np.zeros(q+h)
    for j,(u,v,c) in enumerate(E):
        A[u,j] += 1
        A[v,j] += 1
        cost[j] = c
    for j in range(h):
        A[n+2*j:n+2*j+2,q+j] = -2
    for sigma in product((0,1),repeat=h):
        demand = [1]*n+[a for a in sigma for _ in range(2)]
        T = {i for i,v in enumerate(demand) if v}
        upper = [(len(S[i])-a)//2 for i,a in zip(I,sigma)]
        r = b-sum(a*c for a,c in zip(w,sigma))
        cons = [LinearConstraint(A,demand,demand),LinearConstraint(cost,-np.inf,k)]
        for low,high in ([(-np.inf,r-1),(r+1,np.inf)] if unequal else [(r,r)]):
            test = LinearConstraint([0]*q+[2*a for a in w],low,high)
            while True:
                stats['solves'] += 1
                sol = milp(cost,integrality=[0]*q+[1]*h,
                           bounds=Bounds(0,[n]*q+upper),constraints=cons+[test],
                           options={'mip_rel_gap':0.0,'presolve':False})
                if sol.status==2:
                    break
                if not sol.success:
                    raise ArithmeticError(sol.message)
                y = [2*round(z)+a for z,a in zip(sol.x[q:],sigma)]
                assert (sum(a*v for a,v in zip(w,y))==b)!=unequal
                P = cheapest(G,I,y)
                if P is not None and sum(profile(P,len(S)))<=2*k:
                    return P
                violated = list(cuts(N,E,sol.x[:q],T))
                if not violated:
                    raise ArithmeticError('no separating cut at an invalid numerical point')
                stats['cuts'] += len(violated)
                for row in violated:
                    cons.append(LinearConstraint(row+[0]*h,1,np.inf))
    return None


if __name__=='__main__':
    stat = Counter()
    def run(*args):
        return oracle(*args,stats=stat)

    # Two fractional blue triangles with a single red bridge.
    tri = (6,{(0,1),(0,2),(1,2),(3,4),(3,5),(4,5)},[{0},{3}],{(0,1)})
    assert run(tri,0,[0],[1],0,False) is None and stat['cuts']
    assert run(tri,1,[0],[1],1,False) is not None
    # A local HiGHS presolve returned infeasible on this feasible query.
    reg = (6,{(2,4),(1,2),(0,4),(2,5),(1,3),(3,5)},[{1,4},{0,2,5}],{(0,1)})
    assert run(reg,2,[0],[2],4,False) is not None
    rng = Random(908)
    count = 0
    cases = [(4,{(0,1),(2,3)},[{0,1,2},{0,2,3}],{(0,0),(0,1),(1,1)})]
    for _ in range(42):
        n,p = rng.choice([4,6,8]),rng.randint(1,4)
        S = [{v for v in range(n) if rng.randrange(3)==0} or {0} for i in range(p)]
        B = {e for e in combinations(range(n),2) if rng.randrange(3)==0}
        J = {(i,j) for i in range(p) for j in range(i,p) if rng.randrange(2)}
        cases.append((n,B,S,J))
    for G in cases:
        p = len(G[2])
        Y = {profile(P,p) for P in direct(G)}
        for k in range(G[0]//2+1):
            rows,P = solve(G,k,engine=run)
            A = [y for y in Y if sum(y)<=2*k]
            assert bool(rows)==bool(A) and all(y in A for y in rows)
            assert not A or len(rows)-1==system(A,p).rank()
            assert (P is not None)==any(sum(y)==2*k for y in A)
            count += 1
    print('MILP vs enumeration',count,'target queries',dict(stat))

