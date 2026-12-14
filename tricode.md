# Easy counts, hard support at an exact weight

A blue matching already suffices to encode general Exact Matching
by subdivision, as noted in [switchslot.md](switchslot.md). Here
we study the stronger restriction that blue is a perfect matching
and red is a disjoint union of triangles. Even in a family with an
explicit formula for all attainable counts, compiling the feasible
blue subsets at one promised weight can take exponential size.

## 1. Two triangle replacements

Let H be a simple cubic graph on n vertices. Replace each vertex
by a triangle with one port for each incident edge, retaining the
old edges between their ports, to get G. Do this once more to G
to get F. Color only the last triangles red. Thus F has 9n vertices
and m=9n/2 blue edges, all pairwise disjoint.

A subset of blue edges extends to a perfect matching exactly when
the omitted blue edges form an even subgraph of G. Indeed each
last triangle needs either zero or two vertices paired internally.
The red completion is unique. Throughout, an even subgraph is an
edge subset with every degree even, including the empty subset.

**Exact spectrum.** If g is the girth of H, the possible numbers
of omitted blue edges are exactly

    {0,3,6,...,3n} union [2g,3n] in the integers.

Subtract from m to get the blue counts. To prove this, project an
even subgraph of G to its old edges. This gives an even subgraph
of H. If it has w edges it visits w vertices, since each nonzero
degree is two. At a visited vertex the internal choices have
sizes one and two. Elsewhere they have sizes zero and three.
The total is precisely

    2w + a + 3b,       0 <= a <= w,    0 <= b <= n-w.

For w=0 this gives the progression. For w positive, w >= 3
and the intervals over b overlap or touch, filling [2w,3n].
The shortest cycle suffices. This also constructs witnesses by
ordinary shortest-cycle search and local choices.

### Partial first replacement

Here is a polynomial extension. Expand only a subset S on the
first pass, then expand every vertex on the second. Write s=|S|
and T=V(H) minus S. Suppose s >= |T| and H[T] has maximum degree
at most two. For an even subgraph of H visiting x vertices of S
and y of T, the omission counts are

    2x+y+a+3b,        0 <= a <= x,    0 <= b <= s-x.

For x >= 2 its interval [2x+y,3s+y] contains 3s. Thus all such
subgraphs together give one interval if any exist. Find its ends
by minimizing 2x+y and maximizing y subject to x >= 2. In the
single triangle replacement of all of H, a perfect matching uses
one internal edge exactly at the visited vertices of the projected
even subgraph. Enumerate two distinct visited vertices of S and
which one external edge each retains, deleting their other external
options. Ordinary weighted perfect matching with internal weights
2 on S and 1 on T, or 0 on S and 1 on T, gives the two extrema.
Either extremal witness suffices on its side of 3s.

For x=0 use subset sums of the cycle component lengths in H[T].
For x=1 guess the visited S vertex and two of its T neighbors.
Enumerate the at most two simple paths joining them in H[T],
then add any disjoint cycle components by subset sums. These
cases and the formula above give the full spectrum and witnesses.

## 2. An exact-weight obstruction to compiling all answers

Return to full replacement. Take simple 3-vertex-connected cubic
expanders H, with n divisible by four and edge expansion at least
a fixed h>0. Such families exist, for example by the random regular
graph results reviewed in [Ellis, The expansion of random regular
graphs, including Appendix 1](https://snap.stanford.edu/class/cs224w-readings/ellis11expansion.pdf).

Use one bit per blue edge for omission. Only inputs with exactly
m/2 ones matter. Write L for this layer and P for its valid inputs.
Mark the 3n/2 old edges of H among the m coordinates. A rectangle
is a product of arbitrary sets of assignments on two complementary
coordinate sets. Call it balanced when each side has at least a
third of the marked coordinates.

**Theorem.** Let A be the union of q balanced rectangles, each
free to use a different partition. For any fixed positive constants
alpha and beta, if

    |A intersect P| >= alpha |P|,       |A intersect L| <= beta |P|,

then q = 2^Omega(n) in the lower-bound sense. Overlap is allowed.
There is no restriction outside L. In particular constant recall
and constant precision on the promised layer suffice. The result
also holds for the size of a decomposable negation normal form
(DNNF) meeting the same conditions.

The proof uses cycle-space parity constraints as in Tseitin formulas.
For background see [Tight Bounds for Tseitin Formulas](https://drops.dagstuhl.de/storage/00lipics/lipics-vol236-sat2022/LIPIcs.SAT.2022.6/LIPIcs.SAT.2022.6.pdf).
Here the weight promise and the allowance for extra accepted points
require controlling the mass inside the layer.

### Mass at the center

Write C for the binary cycle space of H. Each member lifts in
2^n ways before conditioning. Under uniform C each edge is fair
and distinct edges are pairwise independent: a nontrivial parity
constraint on one or two coordinates would be a cut of size at
most two, by cycle-cut duality and 3-connectivity. Thus w has mean
3n/4 and variance 3n/8. At least 5/8 of C is within sqrt(n) of
the mean by Chebyshev.

For each such w choose the integers b within sqrt(n) of (n-w)/2
and set a=9n/4-2w-3b. Then |a-w/2| <= 4 sqrt(n).
For large n the two binomial sizes w and n-w are linear in n.
By Stirling's formula each choice gives

    binom(w,a) binom(n-w,b) = Omega(2^n/n)

lifts. Summing gives |P| = Omega(|C| 2^n/sqrt(n)). Conversely
condition on the choices in the smaller of the two groups of
triangles. In the larger group the required binomial mass is at
most O(1/sqrt(n)), giving the matching upper bound. Every member
of C projects from P by the spectrum calculation, but the lower
mass estimate only uses typical members.

### Rank across every balanced split

Split the H edges into A1,A2 according to the marked coordinates
of one rectangle. Let C_i be the subspace of C supported on A_i.
If b vertices see both sides, and c_i counts nonisolated components
of the graph of A_i, the usual graph incidence rank gives

    lambda = dim C - dim C_1 - dim C_2 = b + 1 - c_1 - c_2.

Every nonisolated component has at least three mixed vertices
except possibly a single edge with two mixed ends. Otherwise its
pure vertices could be separated by deleting at most two vertices.
There must be a vertex outside that component, since the opposite
side has at least n/2 edges and could use only the mixed vertices
inside. A component with no pure vertex and at most two vertices
is a single edge by simplicity. At most b/2 single-edge components
occur across both sides since a cubic vertex cannot have degree
one on both. Counting the 2b component incidences yields
c_1+c_2 <= 5b/6.

Each side touches at least n/3 vertices. The smaller pure side
therefore has size at least n/3-b and at most n/2. Its boundary
goes only to mixed vertices, so h(n/3-b) <= 3b. Hence
lambda >= b/6 = Omega(n), uniformly over the splits.

### Errors and overlapping rectangles

Slice one rectangle by the number of ones on its first side,
requiring the complementary count on the other. These at most
m+1 disjoint products partition its intersection with L. For
one product X times Y, classify each side by the vector of
vertex parities contributed by its marked edges in H. A valid
input must have equal vectors. Let x_i,y_i be the two class
sizes and t_i the number of valid inputs in their diagonal block.

For a fixed vector there are at most 2^(dim C_1 + dim C_2)
possible marked projections satisfying both parity systems.
Each has at most 2^n valid lifts. Therefore

    t_i <= min(x_i y_i, M),       M = |C| 2^(n-lambda).

This bounds the true points only. Invalid lifts can occur in the
same diagonal block. Summing sqrt(M x_i y_i) and applying
Cauchy-Schwarz bounds the true count by sqrt(M |X| |Y|).
A second application over slices bounds one rectangle's true
count by sqrt((m+1) M beta |P|), since its entire promised
portion lies in the accepted union. This is exponentially smaller
than |P| by the mass and rank estimates. The union bound proves
the theorem even with different splits and overlapping rectangles.

For DNNF, take binary gates and smooth OR gates by adjoining
tautologies on missing variables, also at the output if needed.
The overhead is polynomial. In an accepting trace descend through
the chosen OR child and through the AND child with more marked
variables until reaching a gate with between one and two thirds
of the marked variables. Smoothness and disjoint AND scopes
guarantee this. For each such gate take all satisfying assignments
on its scope times the union of outside assignments witnessing
an accepting path above it. Decomposability makes every such
combination accepting. These rectangles cover the accepted set,
one per gate suffices. No determinism of OR gates is needed.

## Checks and scope

[tricode.py](tricode.py) compares the distribution with actual
perfect matching enumeration on small graphs, checks partial
spectra and tests the cut dimension calculation. These finite
checks do not formalize the asymptotic proof. The lower bound
applies to representing a family of blue choices. It does not
apply to decision, arbitrary signed arithmetic, or algorithms
constructing just one matching. Indeed the same examples admit
the direct decision and search algorithm in Section 1.

