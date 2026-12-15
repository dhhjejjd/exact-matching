# Cycle closure can overestimate a cut by a superpolynomial factor

The layout search of [masksign.md](masksign.md) bounds sampled
connectivity at a cut by the number of masks minus one. It is
tempting to replace the number by the dimension of their affine
span, or by the connectivity computed from all affordable matchings.
The following family rules out either polynomial bound at the same
cut, even after exhaustive pairwise cycle closure.

For each k >= 1 there is a simple bipartite graph, all edges blue,
a sample of 2^k perfect matchings, and an edge cut S versus T with

* every pair of samples differing on just one alternating cycle,
* sampled mask affine dimension exactly k,
* sampled connectivity 2^k - 1,
* true connectivity at most 32 k^2.

The affine dimension of **all** masks is at most the last bound.
Thus the sample attains the number-of-sampled-masks bound exactly.
The construction is large. This is a pointwise obstruction, not
a comparison of optimal trees or a complexity lower bound.

## A word detecting a difference

Use the width-five construction of
[Barrington (1989)](https://doi.org/10.1016/0022-0000(89)90037-8).
Here are details for the particular word we need. Execute permutations
left to right on five symbols numbered from zero. In image notation let

    A = (1,2,3,4,0),    B = (1,3,0,4,2).
    C = A B A^-1 B^-1 = (4,3,1,0,2).

All three are five-cycles. We want a word of instructions (i,t),
applying transposition t if input bit i is one and doing nothing
otherwise. Its value is A on every nonzero input and identity on zero.

Initially allow constant permutations and arbitrary controlled
five-cycles. A one-bit word is immediate. Recursively split into
halves as evenly as possible. Given words computing the two ORs
with outputs A and B, invert each and append its designated cycle.
The two new words test whether the corresponding halves are zero.
Their commutator gives C exactly when both halves are zero.
Invert and append C, then conjugate to the desired five-cycle.
This duplicates each subword twice. At depth at most ceil(log2 k)
there are at most 4^ceil(log2 k) controlled instructions in total.

Move constants to the right by conjugation. Their final product is
identity by the all-zero input. Expand each controlled five-cycle
into four transpositions controlled by the same bit. The resulting
length h is at most 16 k^2. Reversing the order gives the inverse
because all instructions are involutions.

## From words to perfect matchings

Write N=2^k, L=lcm(1,...,N-1) and m=hL+1. Each shore consists of
pairs (r,s) with r modulo m and s one of the five symbols. Number
the instructions j from zero. For a k-bit integer x define P(x,r)
to be the j-th instruction evaluated on x at r=jL, and identity
at all other positions. Use the perfect matching M_x given by

    (r,s) -> (r+x, P(x,r)(s)).

Take the graph to be the union of these matchings. They are disjoint
as edge sets because their first-coordinate shifts differ.

For x distinct from y, following M_x and returning on M_y advances
the base position by delta=x-y. It visits all m positions because
delta divides L and is coprime to m. At a position r the incoming
inverse operation from y is followed by the outgoing operation
from x. Together they apply the instruction on the bitwise XOR.
For a complete lap the starting position can split this pair of
operations, which only cyclically rotates the permutation product.

Starting at base position zero, the visit time of jL is jL/delta
modulo m. These are integers, in increasing order for positive
delta and reversed cyclic order for negative delta, since
(h-1)L/|delta| < m. Thus the sheet permutation after a lap is
conjugate to A or its inverse. It has one orbit on five symbols.
The comparison permutation therefore has one orbit on all 5m
positions, proving the single-cycle assertion. Flipping individual
cycles between samples can never add a new sample here.

## The cut

Put in S all edges whose right endpoint has symbol zero. For a
difference space U use connectivity

    dim projection_S U + dim projection_T U - dim U.

Each sample has private edges on both sides. Thus both projections
are injective on the sampled difference space, of dimension N-1.

Right mask coordinates are fixed. Each left coordinate at a query
position depends on just one bit. Only the two symbols of the
transposition can change. This gives sampled affine dimension at
most k. It is exactly k: on an input with a single set bit the word
moves symbol zero, so some instruction for that bit moves zero.
The mask at that position on symbol zero reads the complement of
the bit. Consequently the sample masks realize a k-dimensional
cube up to affine embedding.

For the full difference space, the only vertices incident with both
sides are at most 2h left query vertices. Here is why this bounds
connectivity in this example. The average of all samples is strictly
positive on every graph edge. The full difference space is the
kernel of the vertex-edge incidence matrix: perturb this average a
small distance in either direction of any rational kernel vector.
The resulting nonnegative doubly stochastic matrices are convex
combinations of perfect matchings in the support, by repeatedly
subtracting a minimum entry on a support perfect matching given by
Hall's theorem and rescaling.

On that kernel take the incidence sum of the S restriction. Its
image is supported on the mixed vertices. Its kernel is exactly
the direct sum of the two spaces of kernel vectors supported on
individual sides. Rank-nullity gives image dimension equal to true
connectivity, hence at most 2h. This also identifies true connectivity
with the affine dimension of all masks here.

## Checks and scope

Run `python samplegap.py` with SymPy. The script tests every input
to the word for k=1 through 8. It builds the graphs for k=1,2,3,
traverses every pairwise comparison, and computes true connectivity
independently by bipartite cycle dimensions |E|-|V|+components
on the graph and the two sides. These small explicit examples
check the mechanism, not the asymptotic gap. There is no formal
verification.

The sample is admissible for the closure rule. We do not claim it
arises from every choice of the layout search. In fact its private
edges can be grouped by sample on another tree. This leaves room
for a different optimization argument, or for closure using more
than two matchings at once. General Exact Matching remains open here.
