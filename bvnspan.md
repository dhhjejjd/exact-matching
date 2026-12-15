# Cubic exchanges on solid graphs and compression of matching totals

Given two lists of perfect matchings using every edge equally
often, an exchange replaces at most three entries by the same
number of perfect matchings with the same combined edge multiset.
Repetitions are allowed. An auxiliary list can be used during
the exchanges and must be restored at the end.

**Theorem 1.** On an n-vertex, m-edge solid matching covered graph
there is a **single** auxiliary list of size O(n m^3) that works
for all pairs of lists, whatever their lengths. In particular the
integer relations among perfect matching vectors are generated
over the integers by relations of degree at most three.

**Theorem 2.** Give the edges arbitrary binary-encoded integer
weights, including negative weights. Let s be the number of
different perfect matching totals. Without knowing s or the totals
we can compute integer edge weights of total span at most

    (2 * 6^s + 1)^(s-1) - 1

in deterministic time 2^O(s^2) times a polynomial in the input
length. The new total of any perfect matching determines its
old total by a computable decoder. The encoder may refine ties.

Both statements allow parallel edges and products of components.
Delete edges in no perfect matching first. The promise is on
the remaining components. Handle nonexistence separately.
Solid includes all bipartite graphs and, after this pruning,
all graphs whose fractional perfect matching polytope is integral.

The second theorem extends the compression in
[fermionoid, Section 9, commit 5eb8ff2](https://github.com/fermionoid/deterministic-exact-matching/blob/5eb8ff222a4c24ac3f570036ad039948b7d8f7a8/research/span.md)
beyond bipartite graphs. The span algorithm in Sections 2–8 of
that draft is bipartite. **Here the reduction to bounded span
is proved, not an FPT algorithm for bounded span on solid graphs.**

For context see [Mori, Motomura, Ohsugi and Tsuchiya](https://arxiv.org/abs/2501.19209)
on toric ideals and edge colorings. Our theorem allows a common
auxiliary list. It makes no assertion of connectivity without
that list or of a polynomial bound on the number of exchanges.
Even with auxiliary lists, degree two cannot suffice on K3,3.
There the six permutations have a relation between the even
and odd triples, and the union of any two distinct permutations
has only one nontrivial alternating cycle, giving no quadratic move.

## 1. Structural facts and the reduction to local moves

All graphs are loopless. A matching covered graph is connected
and every edge occurs in a perfect matching. A tight cut has
one crossing edge in every perfect matching. Contract either
shore to obtain two smaller graphs, retaining crossing edge
identities. Perfect matchings glue precisely when the two
projections use the same crossing edge.

We use the standard tight cut decomposition into bipartite
pieces and bricks. A brick is a nonbipartite matching covered
graph with no nontrivial tight cut. We use the characterizations
in [Zhang and Li, Theorems 2.1–2.3](https://arxiv.org/html/2612.07227v1#S2.SS1).
A brick is 3-connected and bicritical (deleting any two distinct
vertices leaves a perfect matching). Solidity is equivalent to
solidity of every brick. For a brick, solidity is equivalent
to the Birkhoff–von Neumann property, abbreviated BvN:

    {x >= 0 : each vertex has incident sum 1}
       = convex hull of perfect matching vectors.

BvN survives edge deletion by restriction to a face. It
also passes to tight cut contractions of matching covered
graphs. Given a fractional point on one contraction, complete
it on the other by mixing one perfect matching per crossing
edge in its prescribed proportions. Project a perfect matching
decomposition of the resulting point back. Another consequence
used repeatedly is that **every nonnegative integral regular
edge multiset** of a BvN graph splits into perfect matchings.
If the degree is positive, normalize and remove a perfect
matching on the support, then repeat.

Here are three ways of lifting the auxiliary-list assertion.

* For a tight cut, lift each child's auxiliary list by completing
  each entry arbitrarily on the opposite side with the same cut
  edge. Add the two lists. First transform the left projections,
  keeping the multiset of right projections unchanged by pairing
  them again according to the cut edge in each move. Then
  transform the right projections in the same way. Each child
  can ignore the extra copies contributed by the other child's
  list, since identical extra lists occur on both sides.
  Within each cut edge, swaps of two partners now give the
  required pairing. Products of components work with a single
  dummy pairing class.
* Parallel copies can be merged for this connectivity proof.
  Lift the auxiliary list by picking a fixed copy. At each move
  redistribute the old copies among the new occurrences. Finish
  by swapping copies between two matchings at a time.
* Thus we may work on a simple bipartite piece or a simple
  solid brick. In either case we will select a nonempty set D of
  edges occurring together, with H=G-D the support of a proper
  nonempty face. For any two perfect matchings M,N containing
  D, we prove they can be joined by at most two steps through
  matchings containing D, each step A to B satisfying

        A + P_1 + P_2 = B + Q_1 + Q_2,                         (1)

  with P and Q perfect matchings of H. Equalities here are
  multiset equalities. A shorter step can be padded. Section 4
  explains how to supply these matchings without assuming them
  present in the input.

## 2. Bipartite pieces and three thin-edge cases

For a connected bipartite piece with more than one perfect
matching take a facet x_e=0. Such facets exist since the degree
equations and nonnegativity describe the polytope. Let D be
all edges disappearing on the facet. Their affine coordinates
are proportional to x_e on the affine hull since they vanish
on a hyperplane, and the values zero and one force equality.
Thus every matching using e contains D.

Let c be the number of components of H on the same vertices.
A bipartite matching covered support has dimension m-n+c
with c components, by the rank of the degree equations and
the existence of a point positive on the support. Comparing
dimensions gives |D|=c. Every component has equally many holes
on its two sides after removing the edges of D from a matching
containing D. Every component is hit, by connectedness or
because there is just one component. Thus there is one hole
on each side in each component.

On each component take a perfect matching L and orient its
edges right to left and the other edges left to right.
Contracting L gives a strongly connected digraph: each
nonmatching edge belongs to an alternating cycle by matching
coverage, and the underlying graph is connected. From the
left hole to the right hole use a path starting and ending
with nonmatching edges when the holes belong to distinct
matched pairs. This is obtained from a simple path after
contraction. Add the nonmatching path edges to L and subtract
the matching path edges. If the holes are mates just add a
copy of their edge to L. This gives a common multiset of
degree one plus one at each hole. Adding it to M-D or N-D
gives two regular multisets of degree two in H. Splitting
both proves (1) by cross addition.

For a simple solid brick, K4 has no relations except reordering.
The triangular prism and Petersen graph fail BvN by two
disjoint odd cycles covering the vertices. Otherwise take a
thin edge e=uv by [Carvalho, Lucchesi and Murty](https://www.sciencedirect.com/science/article/pii/S0012365X06003281),
also [restated as Theorem 3.1 here](https://users.ime.usp.br/~lucchesi/publications/lckm18.pdf#page=24).
Set D={e}. H=G-e is matching covered, with brick retract K
obtained by bicontractions. A bicontraction identifies a
degree-two vertex and its two neighbors, keeping parallel
edges. In H the neighbors of such a vertex are nonadjacent,
since an edge joining them could not occur in a perfect matching.
We first seek a common multiset in H with degrees one except
two at u,v. As above this suffices.

1. Neither endpoint has degree two in H. Then K=H. Choose
   distinct neighbors x of u and y of v. Add ux,vy to a
   perfect matching of K-x-y.
2. Only u has degree two in H, with neighbors a,b. Contract
   a,u,b to w. Choose a neighbor z of v outside the triple,
   possible since v has degree at least three and uv is absent.
   To a perfect matching of K-w-z add vz,au,ub.
3. Both have degree two with disjoint neighbor sets. Contract
   the two triples to w,w'. Add all four edges of the two
   paths to a perfect matching of K-w-w'.

In the last two cases the displayed contractions give the
retract: outside degrees are unchanged with multiplicity,
and each contracted triple has degree at least four.

## 3. A thin edge on a triangle

The two remaining degree-two vertices u,v share a neighbor g.
Write the path as a,u,g,v,b. Here a and b are distinct, since
otherwise removing a,g separates u,v from the rest. The three
vertices a,g,b are independent in H: each perfect matching
uses two of them to cover u,v. The path contracts to w in K
and J=K-w is the graph off the five vertices. No outside
degree drops, and w has degree at least five. The graph J
is connected and factor-critical by the brick properties of K.
Compare [Zhang and Li, Lemma 3.4](https://arxiv.org/html/2612.07227v1#S3.SS1)
for this configuration.

Every perfect matching containing e uses three arms ax,by,gt
to J. We show that between two such matchings one intermediate
matching suffices so that each consecutive pair shares an arm.

Delete the triangle u,g,v from G. The remaining graph on
J with a,b cannot have a fractional perfect matching, since
putting half on the triangle would give a fractional point
whose support has no perfect matching. Thus it has a stable
set I with fewer neighbors than members. Indeed Hall on the
bipartite double cover gives a deficient set, from which deleting
the vertices also in its neighborhood gives a deficient stable
set. A perfect matching of the double cover would project by
averaging the two orientations to a fractional perfect matching.

Write T for the part of I in J. This is nonempty since a,b
each have at least two neighbors in J. For Z the neighbors of
T in J, factor-criticality gives |Z| at least |T|+1 by deleting
one neighbor and matching T. Hence I contains both a and b,
|Z|=|T|+1, and all neighbors of a,b in J belong to Z.
Consequently x,y are in Z and t must be in T, since otherwise
too few vertices of Z remain to match T. The residual matching
pairs T minus t onto Z minus x,y and matches the rest of J
internally.

Fix t from a first triple (x,y,t). Among pairs of Z, the pairs
whose deletion permits matching T minus t to the remainder
are bases of a rank-two dual transversal matroid. Every element
occurs: for z in Z take a perfect matching of J-z and drop
the edge at t from its matching of T. Thus legal pairs are
precisely pairs from different parallel classes. Equivalently
use [Zhang and Li, Lemma 2.10](https://arxiv.org/html/2612.07227v1#S2).
Keep the first matching off T and Z within J.

For the second triple (x',y',t'), try (x',y,t) or (x,y',t)
as intermediate. If both tests fail, x' is parallel to y and
y' to x, allowing equality within a class. Then (x',y',t)
works. In all cases the intermediate shares gt with the
first matching and an arm with the second.

For a shared arm hc with h in {a,g,b} and c in J, remove
that arm and e from both matchings. On J only c now needs
two further incidences to reach degree two, all other vertices
need one. Add a perfect matching of J-d and the edge cd,
where d is any neighbor of c in J. On the five-vertex path,
for each of the two arm origins other than h add a matching
of the path minus that origin covering the other four vertices.
The resulting degrees are two everywhere. The same additions
worked on both sides. Splitting in H gives (1), since the
removed edges were also identical. This proves the two-step
assertion.

## 4. A polynomial auxiliary list independent of the input lists

Induct on the reductions of Section 1. In a deletion step,
H is BvN and its components again satisfy the promise.
In addition to the recursively available list for H, take
an inventory of m+4 copies of a cover of H by at most m
perfect matchings, one chosen through each edge. Keep the
recursive list separate.

Pair the entries of the two input lists by their status on D.
This is possible by equal edge multiplicities. The vectors

    z_i = (M_i - N_i) restricted to H

sum to zero and have infinity norm at most one. By the
[Steinitz lemma](https://arxiv.org/abs/1707.00481) order the
pairs with all prefix sums of infinity norm at most m.
Process the pairs in this order, changing the inventory by
z_i at each completed pair. Its edge multiplicities at these
times are at least four.

For a pair entirely in H extract N_i from the inventory and
put M_i back. For a pair containing D apply (1) once or twice,
extracting the two P entries and putting the two Q entries
back each time. Between the two steps the inventory has
changed by at most one per edge from the start of the pair.
To extract prescribed entries, subtract their vectors first.
The remainder is nonnegative and regular, hence decomposable
in H. By induction, using the separate recursive list, the
current inventory can actually be rearranged into the prescribed
entries and that decomposition. The recursive list is restored
after each use. Finally the inventory has its initial edge
multiset and the same induction restores its initial list.

A deletion node adds O(m^2) entries and decreases the number
of edges. There are O(n) leaves: the positive potential
max(1,number of vertices minus two) is additive or decreases
at nontrivial tight cut splits and component splits on even
orders. Every path has at most m deletions, as contractions
and simplifications do not increase edge count. Lifting at
splits just adds lengths. This proves Theorem 1. Subtracting
the common auxiliary list formally shows integer generation.

## 5. Computing the code without enumerating the spectrum

On the pruned support the perfect matching polytope is the
intersection of its affine hull with the nonnegative orthant.
For BvN this is immediate. Across a tight cut the affine hull
imposes cut sum one, and both projections lie in their respective
affine hulls. Decompose them and couple the distributions
conditionally on the cut edge. This proves the claim by induction
for solid graphs. It also holds for products. For instance,
take two triangles and as crossing edges just the two edges
from each triangle's vertex zero to the other triangle's
nonzero vertices. This cut is tight and the contractions are
K4 with parallel copies. Yet half on each triangle violates
BvN on the whole graph.

Use a chain of facets defined by setting one edge to zero,
as in the BvN basis construction in
[Silina, Section 3](https://arxiv.org/pdf/2511.03863#page=8).
The asserted orthant description persists on every such face.
At each step take a nonempty proper deletion face with the
largest remaining support. It is a facet since every facet is
a coordinate face and strict inclusion increases support.
Compute support by testing each edge by ordinary matching.
Record the pivot edge and any current matching containing it.
Continue to a unique matching O. For each sample one may flip
from O just the symmetric-difference cycle carrying its pivot.
This keeps the pivot and stays on the same current face,
since both matchings avoid the earlier pivots. It avoids
collecting unrelated changes on other components.
These samples together with
O are an affine basis. Moreover arbitrary prescribed integer
values on the samples, with zero on O, are realized by integer
edge weights. Start at zero and adjust the pivot weights in
reverse order. Each pivot has coefficient one at its own
sample and is absent at all deeper samples and at O.

Write A for the unknown set of totals translated by the
total at O. Consider rational-valued maps p on this finite set
with p(0)=0 preserving all equalities of sums of three entries.
The identity function is one such vector. A rational spanning
set of integer solutions exists with coordinates at most 6^s
in absolute value. Indeed each equation has row norm at most
six. Use a nonsingular pivot minor and Cramer's rule, setting
one free variable at a time to its determinant, and apply
Hadamard's bound.

By Theorem 1 every such assignment to totals respects every
integer relation among perfect matching vectors. This follows
by summing along the exchanges, padding shorter equalities with
zeros and canceling the auxiliary list. Clearing denominators
gives the same for rational relations. Consequently its values
on the affine samples determine all its values by affine
interpolation.

Let b list the distinct nonzero translated sample totals.
For H=1,2,... enumerate vectors v in [-H,H]^length(b) with
integer entries. Assign v to the sample totals, zero to zero,
and extend by the pivot rule. Keep the vector if the resulting
edge form has span at most 2H by minimum and maximum weight
perfect matching, retaining just a linearly independent list.
Restart the list at each H and stop as soon as it spans b over
the rationals. For empty b return the constant code immediately.
The preceding bounded solutions guarantee termination by
H=6^s. We need never check the three-term equations explicitly.

Each retained form has integral totals in an interval of
length at most 2H. Combine the forms as digits in radix 2H+1.
Knowing the lower endpoints recovers each digit by residues
and division even for negative totals. The span bound follows
by a geometric sum. The linear combination giving b recovers
the translated original weight on the samples and hence on
every perfect matching. Restore the offset at O. There are
at most s-1 sample values in b. The triangular substitutions
have polynomial bit complexity, since each step increases
the maximum absolute weight by at most a factor m+1 plus H.
This proves Theorem 2.

## Checks and limits

Run `python bvnspan.py` with NetworkX and SymPy. The compression
implementation uses simple graphs with promised solid support.
The checks use BvN graphs with perfect matchings from the
NetworkX atlas through six vertices, a wheel, K4,4, a ten-vertex
triangle case and the two-triangle example above. They enumerate
perfect matchings independently, check affine basis sizes,
and compute Smith forms of short relations projected away from
the triangular basis. In the triangle example they search
directly for the two-step identities. Signed large weights
test decoding on every matching of the selected small instances.
Five independent squares of equal large gain exercise the search
through H=3.

These tests do not implement the recursive auxiliary-list
construction or formalize the structural theorems. The results
concern matchings and their integer relations, with no assertion
about coefficients of a determinant after identifying variables.
The general deterministic polynomial Exact Matching problem
remains open here.
