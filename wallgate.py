"""Local certificates and finite checks for wallgate.md, Python 3.10+.

Uses exact arithmetic. No grid finder is needed when a specialization
certifying an arc deletion is supplied. A failed test is inconclusive.
"""
from itertools import product

import networkx as nx
import sympy as sp

from cuttensor import cut, ranks


def certifies(D, inputs, outputs, core, arc, weights):
    """Sufficient for deletion on ANY network, even without a grid.

    weights assigns integers to arcs, default zero. At the specialization
    the tested arc must have weight zero. Check the full product bound
    by two flows and an exact Jacobian minor test.
    """
    J = frozenset(core)
    if (arc not in D.edges or not set(arc) <= J or weights.get(arc, 0)
            or any(not isinstance(w, int) for w in weights.values())):
        raise ValueError('invalid deletion or specialization')
    k = ranks(D, inputs)(J)
    l = ranks(D.reverse(), outputs)(J)
    if not k*l:
        return True
    pos = {v:i for i,v in enumerate(D)}
    B = sp.eye(len(D))
    for u,v in D.edges:
        B[pos[v],pos[u]] -= weights.get((u,v), 0)
    if not B.det(method='domain-ge'):
        return False
    B = B.inv(method='DM')
    rows = [[B[pos[o],pos[v]]*B[pos[u],pos[i]]
             for o,i in product(outputs, inputs)]
            for u,v in D.subgraph(J).edges if (u,v) != arc]
    return sp.Matrix(rows).rank() == k*l


def normal_cut(D, U, guard, inputs, outputs):
    """In place. Two cuttensor cuts for a supplied guarded set."""
    U, Z = set(U), set(guard)
    if not U or U & Z or not (U | Z) <= set(D):
        raise ValueError('invalid sets')
    R = D.subgraph(set(D)-Z).reverse(copy=False)
    P = set(nx.multi_source_dijkstra_path_length(R, U, weight=None)) - U
    if any(v in P for u in U for v in D[u]):
        raise ValueError('not normal off guard')
    for L in (Z | P, Z | P | U):
        assert all(v in Z for u,v in D.edges if u not in L and v in L)
        cut(D, L, set(inputs), set(outputs), {})


def shear_test(d):
    """Propagate base matrix and first variations in chronological order."""
    M = sp.eye(d)
    variations = [sp.eye(d)[:,i]*sp.eye(d)[i,:] for i in range(d)]
    for end in reversed(range(1,d)):
        for i in range(end):
            a,b = i,i+1
            for row,col in [(b,a),(a,b)]:
                variations.append(sp.eye(d)[:,row]*M[col,:])
            for row,col,value in [(b,a,1),(a,b,-1),(b,a,1)]:
                for N in [M]+variations:
                    N[row,:] += value*N[col,:]
    assert M.applyfunc(abs) == sp.eye(d)[:,::-1]
    J = sp.Matrix([list(M.T*V) for V in variations])
    assert J.T*J == sp.eye(d*d)


def rectangle():
    """A split three-row rectangle with two observed channels each way.

    Row 1 is transit only. Exterior linkages share vertices, and the
    supply and observation lists are both larger than the core ranks.
    """
    D = nx.DiGraph()
    weights = {}
    def add(u,v,w=1):
        D.add_edge(u,v)
        weights[u,v] = w

    for i,j in product(range(3),range(8)):
        add((i,j,0),(i,j,1))
        if j:
            add((i,j-1,1),(i,j,0),int(i != 1))
        step = -1 if j%2 else 1
        if 0 <= i+step < 3:
            # The first two vertical chains provide off-diagonals:
            # their first arc has weight zero and second has weight one.
            add((i,j,1),(i+step,j,0),int(i == 1 and j < 2))
    J = set(D)
    for i in range(3):
        add(('left',i),(i,0,0))
        add((i,7,1),('right',i))
        add(('right',i),('left',i),0)
    for i in [0,2]:
        add(('in',i),('left',i))
        add(('right',i),('left',i),2)
        add(('left',i),('out',i))
    add(('in',1),('left',0))
    add(('left',2),('out',1))
    I = [('in',i) for i in range(3)]
    O = [('out',i) for i in range(3)]
    e = ((2,7,1),(1,7,0))
    return D,I,O,J,e,weights


def port_test():
    """Explicit cyclic rows, some deficient blocks, compare flow ranks."""
    D = nx.DiGraph()
    h, width, blocks = 5, 10, 7
    n = width*blocks
    for i in range(h):
        nx.add_cycle(D, [(i,j) for j in range(n)])
    for j in range(n):
        col = [(i,j) for i in range(h)]
        nx.add_path(D, col[::-1] if j%2 else col)
    for i in range(2):
        D.add_edge(('s',i),(i,3))
        D.add_edge((i,15),('t',i))
    for A,tag,offset in [(D,'s',1),(D.reverse(),'t',8)]:
        roots = [(tag,i) for i in range(2)]
        rank = ranks(A,roots)
        k = min(rank(frozenset((i,j) for j in range(n))) for i in range(h))
        assert k == 2
        bad = []
        for b in range(blocks):
            J = frozenset(product(range(h),range(b*width+2,b*width+8)))
            ports = frozenset((i,b*width+offset) for i in range(h))
            outside = A.subgraph(set(A)-J)
            ext = ranks(outside,roots)(ports)
            assert ext <= rank(J) == k
            if ext < k:
                bad.append(b)
        assert bad == ([0] if tag=='s' else [1])


def check():
    for d in range(1,9):
        shear_test(d)
    port_test()
    D,I,O,J,e,w = rectangle()
    assert certifies(D,I,O,J,e,w)
    assert not certifies(D,I,O,J,e,{})
    # A single directed chain has no deletable interior arc.
    path = nx.path_graph(4,create_using=nx.DiGraph)
    assert not certifies(path,[0],[3],{1,2},(1,2),{(0,1):1,(2,3):1})
    # A true polynomial relation: rank one through a hub, with
    # two inputs and two observations. An alternate path suffices.
    G = nx.DiGraph([(0,2),(1,2),(2,3),(2,4),(4,3),(3,5),(3,6)])
    assert certifies(G,[0,1],[5,6],{2,3,4},(2,3),
                     {a:1 for a in G.edges if a != (2,3)})
    # Signed products before and after guarded cuts and a certified
    # deletion, checked independently on the same cyclic example.
    from pfspace import mask,span
    G.add_edges_from([(5,2),(6,2),(0,4),(1,4)])
    def joint(H):
        K = nx.Graph()
        K.add_nodes_from(range(12))
        K.add_edges_from((i+5,i-2) for i in range(2,7))
        K.add_edges_from((u+5,v-2) for u,v in H.edges)
        whole = mask(range(5)) | mask(range(7,12))
        vals = [whole]+[(whole^(1<<(o+5)))|(1<<(i+5))
                       for i,o in product([0,1],[5,6])]
        products = [(x,y) for j,x in enumerate(vals) for y in vals[j:]]
        return [[z.get(i,0) for i in range(len(products))]
                for z in span(K,products)]
    A = joint(G)
    assert not certifies(G,[0,1],[5,6],{3,4},(4,3),
                     {(0,2):1,(2,3):1,(3,5):1})
    H = G.copy()
    normal_cut(H,{3,4},{2},[0,1],[5,6])
    assert len(H.edges) < len(G.edges)
    B = joint(H)
    assert certifies(G,[0,1],[5,6],{2,3,4},(2,4),
                     {(0,2):1,(1,4):1,(3,5):1})
    G.remove_edge(2,4)
    C = joint(G)
    assert len(A) == len(B) == len(C) == sp.Matrix(A+B+C).rank() < 15
    print('Passed shear differentials, port flows, exact Jacobian certificates,'
          ' guarded signed coefficient comparison.')


if __name__ == '__main__':
    check()
