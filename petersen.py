"""Finite checks for petersen.md. Requires NetworkX 3.x."""
from collections import Counter
import networkx as nx


def edges(C):
    return [tuple(sorted(e)) for e in zip(C,C[1:]+C[:1])]


P = nx.petersen_graph()
special = {(2,3),(6,8),(7,9)}
rim = [1,2,7,5,8,3,4,9,6]
assert set(edges(rim)) | special | {(0,1),(0,5),(0,4)} == set(P.edges)
for size in (5,6):
    odd = [c for c in nx.simple_cycles(P)
           if len(c)==size and len(set(edges(c))&special)%2]
    from pathlib import Path
    lines = Path(__file__).with_suffix('.md').read_text().splitlines()
    listed = [list(map(int,x)) for line in lines if line.startswith('    ')
              for x in line.split() if len(x)==size and x.isdigit()]
    assert len(listed)==len(odd)
    assert {frozenset(edges(c)) for c in listed}=={frozenset(edges(c)) for c in odd}
    E = Counter(e for c in odd for e in edges(c))
    T = Counter((v,tuple(sorted((c[i-1],c[(i+1)%size]))))
                for c in odd for i,v in enumerate(c))
    assert len(odd)==4*size-14
    assert len(E)==15 and set(E.values())=={2*(size-4)}
    assert len(T)==30 and set(T.values())=={size-4}
    print(size,len(odd),'edge and turn multiplicities',E[(0,1)],T[(0,(1,4))])


def wall(h):
    # Rows 0..h, vertical edges staggered by column parity.
    W = nx.Graph()
    for y in range(h+1):
        nx.add_path(W,[(x,y) for x in range(2*h+2)])
    for y in range(h):
        for x in range(y%2,2*h+2,2):
            W.add_edge((x,y),(x,y+1))
    W.remove_nodes_from([v for v in W if W.degree(v)==1])
    plane = nx.check_planarity(W)[1]
    faces = [plane.traverse_face(a,b) for a,b in W.edges for a,b in ((a,b),(b,a))]
    boundary = max(faces,key=len)
    top = sorted(v for v in boundary if v[1]==0 and W.degree(v)==2)
    bottom = sorted((v for v in boundary if v[1]==h and W.degree(v)==2),reverse=True)
    indices = [5,13,21]
    ends = [top[i] for i in indices]+[bottom[i] for i in indices]
    inside = set(W)-set(boundary)
    core = max(nx.connected_components(W.subgraph(inside)),key=len)
    tips = []
    for row,x in [(0,6),(0,36),(h,2*h-20)]:
        tip = min((v for v in boundary if v[1]==row and set(W[v])&core),
                  key=lambda v:abs(v[0]-x))
        tips.append(tip)
    labels = dict(zip(ends+tips,[2,7,8,3,9,6,1,5,4]))
    assert len(labels)==9
    assert set(edges([labels[v] for v in boundary if v in labels]))==set(edges(rim))
    Q = W.subgraph(set(tips)|core).copy()
    Q.remove_edges_from(list(Q.subgraph(tips).edges))
    tree = nx.minimum_spanning_tree(Q)
    while True:
        leaves = [v for v in tree if v not in tips and tree.degree(v)==1]
        if not leaves:
            break
        tree.remove_nodes_from(leaves)
    assert nx.is_tree(tree)
    assert {v for v in tree if tree.degree(v)==1}==set(tips)
    assert sum(tree.degree(v)==3 for v in tree)==1
    print('wall height',h,'rim and claw OK')


if __name__=='__main__':
    for h in (30,31,42,51):
        wall(h)

