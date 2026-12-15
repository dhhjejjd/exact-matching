# Identical deletion counts and shifted degrees, unbounded static rank ratio

Consider a generic red-blue skew Tutte matrix with independent
edge variables over the rationals. Multiply red entries by z.
Fix one input vertex y. We study the rank h over the edge function
field K of the coefficient rows of the signed deletion Pfaffians
for deleting y and one vertex from a designated set X. This is
the dimension of their K-linear span as polynomials in z.

**Separation.** On the same matching-covered bipartite graph,
two colorings can agree on all of the following:

* the number of perfect matchings at each red count,
* these numbers after deleting y and any other vertex, including
  vertices outside X,
* the primitive degree after every coordinate projection of the
  one-input family and every integer row shift, including the
  corresponding contraction queries.

Yet on X the ranks can be 2 versus 3 at optimal shifted degree
two. More generally at degree m²-1 they can be 2m-1 versus m²
for every m at least two. Thus the ratio is unbounded. The
[degree-one result](rectflag.md) cannot extend by recovering
rank solely from those data. This is not a lower bound for
algorithms that use the coloring or other queries.

Section 4 gives a positive result for a class of cuts, using
ordinary matroid intersection and independent crossing variables.

## 1. Path convention

Start from a simple directed acyclic graph with source s and
designated sinks. Every node lies on a source-to-sink path.
Add a blue return arc to s from each sink. Use a left and
right copy of each node, a blue diagonal edge per node and
a left-to-right edge for each arc. The graph is connected.
The diagonal matching and single return cycles cover all edges
by perfect matchings. All perfect matchings are the diagonal
one or a single return cycle with diagonal edges elsewhere,
since every directed cycle contains s.

Take y the right copy of s. Deleting y and the left copy of v
leaves exactly the matchings corresponding to paths s to v,
including the empty path for v=s. There is no disjoint cycle.
Other deletions with y have no matching by balance. Hence ordinary
path count polynomials determine all the claimed counts.

For the **signed** computation divide by the product of diagonal
variables, absorbing fixed row signs and nonzero row scalars.
The deletion polynomials are then path sums with independent
arc weights times z to the red count. Indeed a path leaves out
the diagonal at each visited node. Divide each arc by its tail
diagonal and negate it for the alternating path sign, leaving
only a terminal scalar. Equivalently expand the inverse of the
triangular matrix with returns removed. Conditional on the
diagonals this rescaling preserves algebraic independence.

For any projection of this column the primitive degree after
shifts equals the global degree width after shifting nonzero
entries minus their common Laurent gcd width. A singleton has
primitive degree zero. Contracting a nonzero coordinate kills
the one-dimensional space, while contracting a zero coordinate
only removes that coordinate. These observations include all
sequences of coordinate projections and contractions.

## 2. First gap at degree two

A fork from a node to a new node consists of a direct blue arc
and a private two-arc path with colors red then blue. Make two
forks from s with endpoints f,g. Each endpoint has count 1+z.
Add three sinks, each receiving an arc from f and one from g.
In the first coloring all f arcs are red and all g arcs blue.
In the second interchange these colors at just the third sink.
Let X consist of all left sink copies. Each still has count
(1+z)², and no other forward count changes.

Write F,G for the generic linear fork polynomials. In the first
coloring the three rows mix the channels zF,G with a generic
three-by-two matrix of rank two. Thus
h=2. In the second coloring the last row mixes F,zG instead.
Take F=z,G=1. Selecting zF,G,F in order
gives z²,1,z. This nonzero determinant witness proves h=3.

The two fork polynomials are coprime. Each sink polynomial is
coprime in the Laurent ring to every other nonzero coordinate:
its two private coefficients are independent and its two channel
polynomials have no common factor. More explicitly, a root of
another row is algebraic over the field excluding both private
coefficients. Vanishing there would require both channels to
vanish. Thus all projection gcd widths agree. On X the unshifted
width is two with unit gcd, and no shift can shorten an
individual width, proving optimality.

## 3. Amplification

Fix m>=2. Make private paths from s to nodes c_j of red counts
m j for j=0,...,m-1. Use one blue arc for j=0 and all-red paths
otherwise. From every c_j add a blue arc to a common node b_0
and to each of m² separate initial nodes u(i,0), 0<=i<m².
Each has count F=sum_j z^(m j).

For stages t=1,...,m-1, give u(i,t) two incoming arcs from
u(i,t-1) and b_(t-1), respectively blue and red in the first
coloring. In the second swap them when t<=i mod m. For t<m-1
make a fork from b_(t-1) to b_t. The final u nodes are the
sinks and give X. At each stage the two incoming predecessors
have equal count polynomial. Induction gives (1+z)^t F at
every stage-t node of either type, independently of swaps.
All private intermediate counts agree too.

Write B for the signed path polynomial of b_0. The b_t polynomial
is B times a product of t linear fork polynomials. In the first
coloring the final rows therefore lie in the span of

    z^(m j)  for 0<=j<m,      z^k B  for 1<=k<m.

These 2m-1 polynomials are independent by residues modulo m.
The actual injection polynomials z times the b_t polynomials
for 0<=t<=m-2 span the second group by triangularity. To see
attainment, select different final rows to transmit each initial
monomial and each injection separately. Set unused incoming
weights on those rows' paths to zero and the selected ones to
one, keeping the common forks generic. This is a nonzero minor
certificate. Thus h=2m-1.

In the second coloring suppress all injections from the b nodes.
In lane i=m j+k transmit only the initial monomial z^(m j).
Exactly k red steps give z^(m j+k), certifying rank m². The
common final count has every degree from zero through m²-1.

For the gcd assertion take any lane node. Its polynomial is
linear in the private initial edge from c_0 to that lane with
a Laurent-unit slope. Thus it is coprime to every nonzero
coordinate independent of that edge. A later node in the same
lane is a monomial multiple of this polynomial plus a nonzero
remainder independent of the private edge, by the intervening
injections. This proves coprimality also for two nodes in the
same lane. All coordinates outside the lanes are unchanged.
Consequently every projected gcd width agrees, and so do all
shifted degrees. Again an individual final width proves that
the unshifted degree on X is optimal.

## 4. A positive cut criterion

In a bipartite graph order the marked biadjacency matrix as

    [ U(z)       E(z) ]
    [ B(z)       D    ].

Assume both diagonal blocks are square and generically invertible,
D is blue, and the lower-left block has nonzero entries only
in columns Y of the first block. Take inputs on right vertices
Y and observe left vertices X in the second block. Crossing
arcs e=(i,j) of E have independent variables x_e and costs k_e.
No acyclicity is required.

On this crossing ground set form two linear matroids:

* the constant columns (D inverse)[j,X] transposed,
* the rational rows z^(k_e) (U inverse)[Y,i] transposed, with
  independence taken over K, not K(z).

Then h is exactly the largest common independent set size.
Indeed block inversion gives the transfer, up to sign, from
the indicated rows of the inverse Schur complement times E D
inverse. Those rows differ from (U inverse)[Y,:] by an invertible
left factor since the correction has columns only in Y. More
explicitly write B=B_0 E_Y^T. The factor is the inverse of

    I - (U inverse)[Y,:] E D^(-1) B_0.

It is invertible by the determinant identity for the Schur
complement. After transposing, dropping this rational right
factor preserves every constant row relation. Clear the common
upstream denominator. The coefficient matrix now factors as
the first representation times diag(x_e) times the second
coefficient representation. Cauchy-Binet gives a distinct squarefree
edge monomial for each crossing subset. Its scalar coefficient is
the product of the two signed minors. Thus exactly common
independence can witness a nonzero minor.

In particular this is deterministic polynomial time if the upstream
inverse plane on the crossing tails has optimal shifted degree at
most one. Apply [rectflag.md](rectflag.md) and [shiftone.md](shiftone.md)
to that plane. Repeated tail occurrences simply duplicate a row
before applying shifts: in the chain formula group occurrences
by their total exponent p_i+k_e and use the corresponding set
of tail names within each group. Copies within a group are
identical. The same name in different groups contributes at
different powers in the constant core, exactly as in the chain
proof. Degree zero uses ordinary ranks per group. The downstream
matroid needs only ordinary minors. Apply [matroid intersection](https://math.mit.edu/~goemans/18433S11/matroid-intersect-notes.pdf)
and restrict X greedily if a row basis is desired. The resulting
output degree is unrestricted.

## Verification

[swapgap.py](swapgap.py) compares direct bipartite matching counts
with paths on the small examples and evaluates signed triangular
systems modulo a prime at distinct parameters for lower-bound
witnesses. It also checks the cut formula against symbolic signed
minors on small blocks by enumerating common independent sets.
These checks are not formal verification. The separation concerns
one specified input, not every possible input simultaneously.
General deterministic polynomial-time Exact Matching remains open.
