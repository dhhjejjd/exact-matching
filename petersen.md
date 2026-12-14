# An obstruction in Escher walls and a packing bound for pins

Continue with the symmetric assignment model in [turns.md](turns.md).
The label graph H has both blue directions on each edge and red
identities. Assume that at a specified minimum A each single flip
gains at most two. Let p be the maximum number of vertex-disjoint
odd cycles in H.

**Theorem.** There is a function of p alone bounding the number of
labels whose deletion makes H bipartite. Consequently, whenever the
opposite parity to the all-red maximum occurs, a number of pins
bounded in terms of p forces its optimum. No connectivity, density
or bound on the number of fixed labels is needed.

This is a structural certificate statement. It gives no explicit
small bound. The optimum in this symmetric model is already determined
by a shortest odd cycle. The proof uses Reed's Escher-wall theorem,
as stated in [Huynh, Joos and Wollan, Section 4, Theorem 18](https://arxiv.org/pdf/1605.07082#page=14).

## Transition sums on a subdivision

Recall the construction in [minor.md](minor.md). Contract the swaps
of A in H to pairs, retaining singletons and deleting swap edges.
Give the two ports of a pair opposite bits and singletons bit zero.
In the resulting multigraph K assign each edge the bit one plus its
two port bits modulo two. Replace bit-zero edges by paths of length
two and bit-one edges by paths of length three to obtain G.

Each simple cycle of G projects to a simple cycle in K, possibly a
digon. Its gain is the number of pairs visited at the same port
minus the number of singletons on it. This counts one alternating
flip at A as in [turns.md, Section 1](turns.md), hence belongs to
[0,2]. Its parity is the length parity in G. **Every odd cycle of
G therefore has gain one.** The gain is a sum of local contributions
depending only on the two incident cycle edges at each vertex.
Subdivision vertices contribute zero.

## A forbidden Petersen subdivision

Use a nine-vertex rim in cyclic order

    1 2 7 5 8 3 4 9 6

with a central vertex 0 joined to 1,5,4. Add three special edges
23, 79 and 86 to obtain the Petersen graph. Consider a subdivision
in which cycle parity equals the parity of the number of special
edges used. In particular this holds if the ordinary part is
bipartite and each special path breaks its two-coloring.

Here are two lists of cycles, with the final return implicit.

    01234  01685  04975  12796  43869  57238
    012385 012794 016834 016975 043275
    049685 123496 127586 438579 238697

Each cycle uses an odd number of special edges. In the first list
each of the fifteen edges occurs twice, and in the second each
occurs four times. At a cubic vertex with three incident edge
counts all equal to 2s, the three unordered pairs of incident
edges must each occur s times, by adding the two pair counts
involving each edge. Thus each local transition at a branch vertex
occurs twice as often in the second list. The same ratio holds on
every internal path vertex by the edge counts. The sum of gains
in the second list must be twice the first, giving 10 = 2 times 6.
This contradiction rules out the subdivision.

## Extracting the obstruction from a wall

Use the [Escher-wall definition](https://arxiv.org/pdf/1605.07082#page=13)
with a bipartite wall and disjoint parity-breaking paths linking
top bricks to bottom bricks in reversed order. In a wall of height
at least 50 take paths 6,14,22. Clockwise along the perimeter their
ends occur in order 2,7,8 on top and 3,9,6 on the bottom, where
these digits denote the corresponding Petersen labels. This order
uses the fact that the bottom row is traversed in reverse.

Place tips 1,5,4 respectively in the perimeter gaps from 6 to 2,
7 to 8 and 3 to 9. They may be chosen at inward wall edges on
the top before the first path, on the top between paths 14 and 22,
and on the bottom between paths 6 and 14. The gaps leave multiple
whole bricks to choose from. The inward edges lead to the same
interior component because the inner horizontal rows are connected by
the staggered vertical edges away from the two side boundaries.
The same connections persist under subdivision. A minimal tree
joining the tips through that component is a subdivided claw with
one branch vertex 0. Its interior avoids the perimeter and all
three extra paths.

Equivalently, if attachments are specified within boundary bricks
rather than on their outer segments, take a perimeter one brick
layer inward. Extend each selected end inside its own brick to the
inner horizontal boundary, stopping at first contact and avoiding
the inner wall otherwise. The six bricks are separated. These
extensions lie in the bipartite wall and preserve the parity break.
The same gap and claw construction works there.

The perimeter, claw and three paths give the forbidden subdivision.
Indeed in the bipartite part color differences telescope around
cycles, and each extra path contributes exactly one parity mismatch.

## Returning to the assignment

Write f for the function in Reed's theorem. Put k = max(50,p+1).
Disjoint odd cycles of G lift to disjoint odd cycles of H. Project
to K and, when the two ports at a pair differ, use its swap edge
to connect them in H. This expands disjoint node sets into disjoint
label sets. The expanded length has the required parity by the
definition of the edge bits. Hence k disjoint odd cycles in G are
impossible. The wall alternative was just excluded, so deleting
at most f(k) vertices makes G bipartite.

Project a deletion of an internal path vertex to either original
endpoint. After at most f(k) deletions from K, all surviving cycles
have bit sum zero. Sum bits from a root in each component to get
potentials, and color surviving H labels by potential plus port bit.
This is a bipartition after deleting at most 2f(k) labels.

Pin all arcs entering or leaving those labels in a best opposite
parity permutation. The remaining free rows and columns have fixed
sets of colors, and a free edge is blue exactly when its endpoint
colors differ. The parity of the blue count is thus fixed. At most
4f(k) pins suffice for ordinary maximization to attain the desired
value.

Run [petersen.py](petersen.py) with NetworkX 3.x for direct checks
of the transition counts and sample wall layouts. Reed's theorem
is cited, not formally verified here. There is no Lean formalization
or priority claim. The parameter p can grow, and the argument
does not apply to general red-blue instances.
