"""Tiny exhaustive verification of strands and determinant signs, see strands.md."""
from collections import Counter,defaultdict
from itertools import combinations,product,permutations
from random import Random
import networkx as nx


def cycles(next_slot):
    found = []
    seen = set()
    for s in next_slot:
        if s in seen:
            continue
        path = set()
        while s in next_slot and s not in seen:
            path.add(s)
            seen.add(s)
            s = next_slot[s]
        if s in path:
            part = {s}
            u = next_slot[s]
            while u!=s:
                part.add(u)
                u = next_slot[u]
            found.append(part)
    return found


def analyze(paths,outputs):
    # Each path: start slot, gap, layer, base arc IDs, vertex IDs.
    inc,out = defaultdict(list),defaultdict(list)
    mult = Counter()
    entry = {}
    for idx,(slot,g,h,edges,verts) in enumerate(paths):
        end = ('end',outputs[idx])
        for v,i,j in zip(verts,edges,edges[1:]+(end,)):
            inc[v].append(i)
            out[v].append(j)
        mult.update(edges)
        entry[edges[0]] = (slot,g,h)
    H = nx.Graph()
    for v in inc:
        if len(inc[v])==1:
            H.add_edge(inc[v][0],out[v][0])
        else:
            for side in (inc[v],out[v]):
                if side[0]!=side[1]:
                    H.add_edge(*side)
    move,mate = {},{}
    free = 0
    for S in nx.connected_components(H):
        if any(e[0]=='end' for e in S):
            continue
        ends = sorted(S&entry.keys(),key=lambda e:entry[e][2])
        if not ends:
            free += 1
            continue
        assert len(ends)==2
        (a,g,i),(b,g2,j) = [entry[e] for e in ends]
        assert i==0 and j==1 and g==g2
        move[a],move[b] = b-g,a+g
        mate[a],mate[b] = b,a
    components = cycles(move)
    index = {v:i for i,S in enumerate(components) for v in S}
    glue = nx.Graph()
    glue.add_nodes_from(range(len(components)))
    pinned = set()
    for v,i in index.items():
        if mate[v] not in index:
            pinned.add(i)
        else:
            glue.add_edge(i,index[mate[v]])
    zero,closed = False,False
    for S in nx.connected_components(glue):
        if not S&pinned:
            free += 1
            zero |= len(S)%2==1
            closed |= len(S)==1
    return 0 if zero else 2**free,not closed


def check(gaps,entries,arcs,outputs,stats):
    # Nodes have gaps. Entry (v,a) offers slots a,a+gap[v].
    # Internal arcs preserve gap. Outputs are (v,layer).
    G = nx.DiGraph()
    G.add_nodes_from(range(len(gaps)))
    G.add_edges_from(arcs)
    options = []
    for v,h in outputs:
        choices = []
        for i,(u,a) in enumerate(entries):
            for path in nx.all_simple_paths(G,u,v):
                E = (('in',i),)+tuple(('arc',x,y) for x,y in zip(path,path[1:]))
                choices.append((a+h*gaps[u],gaps[u],h,E,tuple(path)))
        options.append(choices)
    signed = Counter()
    predicted = {}
    possible = set()
    for paths in product(*options):
        slots = [p[0] for p in paths]
        if len(set(slots))<len(slots):
            continue
        minor = tuple(sorted(slots))
        mon = tuple(sorted(e for p in paths for e in p[3]))
        signed[minor,mon] += (-1)**sum(a>b for a,b in combinations(slots,2))
        visits = [(v,p[2]) for p in paths for v in p[4]]
        if len(set(visits))==len(visits):
            val,cert = analyze(paths,outputs)
            assert predicted.setdefault((minor,mon),val)==val
            if cert:
                possible.add(minor)
    for key,c in signed.items():
        assert abs(c)==predicted.get(key,0)
        if key in predicted:
            stats[abs(c)] += 1
    assert possible=={row for (row,mon),val in signed.items() if val}
    return bool(possible)


def obstruction(E):
    # Enumerate ternary directions in the augmented incidence kernel.
    from sympy import Matrix
    slots = sorted({x for e in E for x in e})
    gaps = sorted({b-a for a,b in E})
    A = Matrix([[int(b==x)-int(a==x) for a,b in E] for x in slots]+
               [[int(b-a==g) for a,b in E] for g in gaps])
    M,piv = A.rref()
    free = sorted(set(range(len(E)))-set(piv))
    for values in product((-1,0,1),repeat=len(free)):
        if not any(values):
            continue
        t = dict(zip(free,values))
        for i,j in enumerate(piv):
            t[j] = -sum(M[i,k]*t[k] for k in free)
        if any(v not in (-1,0,1) for v in t.values()):
            continue
        plus,minus = defaultdict(list),defaultdict(list)
        starts = []
        for k,(a,b) in enumerate(E):
            if t[k]==1:
                plus[b-a].append(a)
                starts.append(a)
            elif t[k]==-1:
                minus[b-a].append(b)
                starts.append(b)
        if len(set(starts))!=len(starts):
            continue
        for options in product(*(permutations(minus[g]) for g in plus)):
            nxt = {}
            for g,ends in zip(plus,options):
                for a,b in zip(plus[g],ends):
                    nxt[a],nxt[b] = b-g,a+g
            if len(cycles(nxt))==1:
                return nxt
    return None


if __name__=='__main__':
    stats = Counter()
    E = [(0,1),(2,3),(0,2),(1,3)]
    assert obstruction(E)
    assert not obstruction([(0,1),(1,3),(3,7),(6,7),(4,6),(0,4)])
    o = [(0,0),(0,1),(1,0),(1,1)]
    assert not check([1,2],[(0,0),(0,2),(1,0),(1,1)],[],o,stats)
    # Two slot cycles coupled by strand pairing.
    assert check([1,2,4],[(0,0),(0,6),(1,1),(1,4),(2,3),(2,0)],
                 [],[(v,h) for v in range(3) for h in (0,1)],stats)
    # Three cycles sharing pairs: one linked monomial cancels,
    # while another assignment at the very same slots survives.
    # Each triple (a,b,g) gives a->b and b+g->a+g.
    triples = [(2,0,1),(12,10,1),(22,20,1),
               (0,1,12),(10,11,12),(3,2,18)]
    gaps = [g for a,b,g in triples]
    entries = [(v,k) for v,(a,b,g) in enumerate(triples) for k in (a,b)]
    local = Counter()
    assert check(gaps,entries,[],[(v,h) for v in range(6) for h in (0,1)],local)
    assert local[0] and local[1]
    print('three cycles',local)
    rng = Random(103)
    for _ in range(180):
        gaps = [rng.choice((1,1,2)) for i in range(5)]
        arcs = [(i,j) for i,j in combinations(range(5),2)
                if gaps[i]==gaps[j] and rng.randrange(2)]
        entries = [(v,a) for v in range(5) for a in rng.sample(range(5),2)]
        outputs = rng.sample([(v,h) for v in range(5) for h in (0,1)],4)
        check(gaps,entries,arcs,outputs,stats)
    print('linked monomials by absolute signed coefficient',stats)

