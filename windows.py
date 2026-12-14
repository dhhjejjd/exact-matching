"""Finite checks for windows.md. Python 3.10+, NetworkX 3.x."""
from collections import Counter
from itertools import combinations, product
import networkx as nx


def audit(s, d):
    G = nx.Graph()
    blocks = []
    for i in range(4*d+1):
        a = len(G)
        B = range(a,a+(4 if i%d else 2*s+2*(i//d%2)))
        blocks.append(B)
        G.add_edges_from(combinations(B,2), weight=0)
    for i,B in enumerate(blocks):
        G.add_edges_from(product(B,blocks[i-1]),weight=1)

    # Reference pairs are consecutive. Enter a main block at vertex 0.
    states = []
    shortcuts = []
    for j in range(5):
        B = blocks[j*d]
        states.extend(B[1::2])
        if j in (1,3):
            states.append(B[0])
        if j<4:
            shortcuts.append((states[-1],blocks[(j+1)*d][0]))
    # Alternate port at block 2 for references pairing its two usual ports.
    shortcuts.append((shortcuts[1][0],blocks[2*d][2]))
    G.add_edges_from(shortcuts,weight=0)
    assert len(set(states))==len(states)
    arcs = list(zip(states,states[1:]+states[:1]))
    plus = [(a,b^1) for a,b in arcs]
    minus = [(b^1,b) for a,b in arcs]
    assert all(a^1!=b and G.has_edge(a,b) for a,b in plus)
    assert sum(G[a][b]['weight'] for a,b in plus)==1

    # Enumerate shortcut selections and every binary join multiplicity
    # pattern consistent at intermediate cliques. Removing two parallel
    # crossings frees two vertices on each side that can pair internally.
    costs = []
    for choice in product((0,1), repeat=5):
        ends = Counter(x for bit,e in zip(choice,shortcuts) if bit for x in e)
        if max(ends.values(),default=0)>1:
            continue
        bits = (choice[0],choice[1]+choice[4],choice[2],choice[3])
        for joins in product((0,1), repeat=4):
            if all((bits[i]+bits[i-1]+joins[i]+joins[i-1])%2==0
                   for i in range(1,4)) and all((bits[i]+joins[i])%2
                                                  for i in (0,3)):
                costs.append(1+d*sum(joins))
    assert min(costs)==2*d+1

    F = nx.MultiGraph()
    for v in range(0,len(G),2):
        F.add_edge(v,v+1)
        F.add_edge(v,v+1)
    for e in minus:
        F.remove_edge(*e)
    F.add_edges_from(plus)
    assert all(k==2 for v,k in F.degree())
    odd = sorted(len(C) for C in nx.connected_components(F) if len(C)%2)
    assert odd==[2*s+1]*2

    def completion(i,r):
        chosen = (plus+plus)[i:i+r]
        used = {x for e in chosen for x in e}
        assert len(used)==2*r
        H = G.copy()
        H.remove_nodes_from(used)
        match = list(nx.min_weight_matching(H))
        assert len(match)*2==len(H)
        full = {frozenset(e) for e in chosen+match}
        assert all(frozenset(e) not in full for e in (minus+minus)[i:i+r])
        return sum(G[a][b]['weight'] for a,b in chosen+match)

    assert max(completion(i,s) for i in range(len(arcs)))==d
    assert completion(s+(s+2)-1,s+1)==2*d+1
    print('s,d,n,odd optimum,odd components:',s,d,len(G),min(costs),odd)


if __name__=='__main__':
    for params in [(3,2),(4,4),(6,6)]:
        audit(*params)

