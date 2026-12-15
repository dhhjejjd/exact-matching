"""Exact small LP and separation checks. NetworkX, SymPy, double.py, oddhit.py."""
from collections import Counter
from itertools import combinations
from math import lcm
import networkx as nx
from sympy import Rational
from sympy.solvers.simplex import linprog
from oddhit import minimum
from double import all_pm, keep, simple_parts


def arcs(E,M,m):
    fixed = {u:i for i in M for u in E[i][:2]}
    for i,(u,v,c,z) in enumerate(E):
        if i not in M:
            for a,h in ((u,v),(v,u)):
                j = fixed[h]
                x,y,d,r = E[j]
                yield a,x+y-h,(z-r)%m,i,j


def separate(n,E,M,m,toll):
    """Return the minimum matching slack and least nonzero circuit toll."""
    assert all(x>=0 for x in toll) and all(toll[i]==0 for i in M)
    den = lcm(*(int(Rational(x).q) for x in toll))
    F = [(u,v,int(den*(c-toll[i])),z) for i,(u,v,c,z) in enumerate(E)]
    Y = minimum(n,F)
    slack = sum(E[i][2]-toll[i] for i in Y)-sum(E[i][2] for i in M)
    D = list(arcs(E,M,m))
    answer = None
    for s in range(n):
        dp = {s:{0:(0,())}}
        for _ in range(n):
            nxt = {}
            for a,(u,v,z,i,j) in enumerate(D):
                for r,(d,path) in dp.get(u,{}).items():
                    keep(nxt.setdefault(v,{}),(r+z)%m,(d+toll[i],path+(a,)))
            dp = nxt
            for r,(d,path) in dp.get(s,{}).items():
                if r and (answer is None or d<answer[0]):
                    answer = d,path
    if answer is None:
        return slack,Y,None,None
    C = next(c for c in simple_parts(answer[1],[a+(0,) for a in D])
             if sum(D[j][2] for j in c)%m)
    return slack,Y,answer[0],Counter(D[j][3] for j in C)


def solve(n,E,m=2):
    """Finite exact reference LP on simple graphs with all edges allowed."""
    M = minimum(n,E)
    pm = list(all_pm(set(range(n)),E))
    assert M is not None and set.union(*pm)==set(range(len(E)))
    cost = lambda T:sum(E[i][2] for i in T)
    label = lambda T:sum(E[i][3] for i in T)%m
    truth = min((cost(T)-cost(M) for T in pm if label(T)!=label(M)),default=None)
    J = sorted(set(range(len(E)))-M)
    A,b = [],[]
    for T in pm:
        if T!=M:
            A.append([int(i in T) for i in J]+[0])
            b.append(cost(T)-cost(M))
    D = {(u,v):(z,i) for u,v,z,i,j in arcs(E,M,m)}
    G = nx.DiGraph()
    G.add_edges_from(D)
    raw = []
    for C in nx.simple_cycles(G):
        path = [D[u,v] for u,v in zip(C,C[1:]+C[:1])]
        if sum(z for z,i in path)%m:
            counts = Counter(i for z,i in path)
            A.append([-counts[i] for i in J]+[1])
            b.append(0)
            raw.append(sum(E[i][2] for z,i in path)
                       -sum(E[i][2] for u in C for i in M if u in E[i][:2]))
    assert raw
    obj,point = linprog([0]*len(J)+[-1],A,b)
    toll = dict.fromkeys(range(len(E)),0)
    toll.update(zip(J,point[:-1]))
    values = list(toll.values())
    slack,Y,t,C = separate(n,E,M,m,values)
    assert slack==0 and t==-obj and sum(values[i]*h for i,h in C.items())==t
    assert truth is None or truth>=t
    return min(raw),t,truth,values


def gap(L):
    edges = [(0,1),(0,2),(0,5),(1,2),(1,3),(1,4),(2,5),(3,4),(3,5),(4,5),(0,3)]
    return [(u,v,c,int(u>=3)) for (u,v),c in zip(edges,[0,1,1,1,1,2,0,0,1,0,L])]


def prism(L):
    return [(0,1,0,0),(0,2,1,1),(1,2,0,0),(3,4,0,0),(3,5,0,0),
            (4,5,0,0),(2,5,0,0),(0,3,L,1),(1,4,L,1)]


if __name__=='__main__':
    E = [(i,j,c,{(0,2):-1,(1,3):1,(1,4):1}.get((i,j),0))
         for (i,j),c in zip(combinations(range(6),2),[0,3,5,2,6,1,2,3,5,0,4,6,1,2,0])]
    cheap = [T for T in all_pm(set(range(6)),E) if sum(E[i][2] for i in T)<=8]
    bits = [tuple(int(i in T) for T in cheap) for i in range(15)]
    assert all(len(set(v))==2 for v in bits)
    assert len(set(bits+[tuple(1-x for x in v) for v in bits]))==30
    for S in combinations(range(6),3):
        assert any(all((E[i][0] in S)!=(E[i][1] in S) for i in T) for T in cheap)
    for m in (2,17):
        assert solve(6,E,m)[:3]==(7,8,9)
    print('complete graph gap and affordable bits checked')
    for L in (7,31,1001):
        E = gap(L)
        pm = list(all_pm(set(range(6)),E))
        assert len(pm)==6
        assert set.union(*(T for T in pm if sum(E[i][2] for i in T)<=L+1))==set(range(len(E)))
        for S in combinations(range(6),3):
            assert any(all((E[i][0] in S)!=(E[i][1] in S) for i in T) for T in pm)
        for m in (2,17):
            raw,t,truth,values = solve(6,E,m)
            print('gap',L,m,raw,t,truth,values)
            assert t<=4 and truth==L+2
        raw,t,truth,values = solve(6,prism(L))
        print('prism',L,raw,t,truth,values)
        assert raw==1 and t==truth==L
