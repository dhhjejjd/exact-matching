# Arbitrary slot deletion for paired adjacency rows

The [treegap](treegap.md) rank formula used all slots. Here we
give a deterministic polynomial algorithm for **every submatrix**
of the same matrix, with unrestricted balance dimension. In particular
one may delete slots that are occupied by singleton prefix rows.
The key step is to turn a tied constant column into a choice of
columns of a generic skew matrix. Treating the two copies of each
coefficient as independent would already fail on the even paths.

## Statement

For a simple graph H let A have independent directed variables
a_ij on its adjacency support. Let c have independent entries c_i,
C = diag(c), and let column ij of J have a_ij at i and a_ji at j
and zeros elsewhere. Work over the rational function field over Q.

    M = [ c   A   0 ]
        [ 0   C   J ]

Select any low rows I, high rows K, vertex columns V, edge columns F
and optionally the constant column. We compute the rank of this
restriction, hence also bases by greedy extension. The transfer
interpretation requires distinct slots as in treegap.md.

## 1. Eliminate edge columns

Use the spanning graph with edge set F, including isolated vertices.
Call a component free if it is a tree entirely in K. Let b be their
number. A left annihilator of the selected J block, extended by zero
off K, satisfies

    alpha_i a_ij + alpha_j a_ji = 0    (ij in F).

Nonzero values propagate, and a cycle forces an impossible identity
between distinct monomials. Hence each free tree gives one direction,
normalized to one at a root. The edge columns contribute |K|-b
to rank. In the quotient we keep all selected low rows and exactly
one high row h_T per free tree T, the indicated combination. Indeed
this projection kills precisely the edge-column span on the selected
high coordinates.

Multiply each selected low row i in a free tree by alpha_i.
On that tree the surviving edge variables in A are now skew pairs

    x_ij = alpha_i a_ij = -alpha_j a_ji.

The high row has d_i = alpha_i c_i in vertex column i when retained.
The same d_i occurs in the constant column at low row i when present.
All these x (one orientation per edge), d and other surviving low
entries are algebraically independent apart from the stated ties.
To see this, keep the nonroot alpha values as auxiliary variables.
One recovers both orientations from x and the two endpoint scales,
and recovers all scaled constants and remaining outgoing variables
by division. This is a rational change of coordinates with rational
inverse. Variables in components without a remaining high row need
no change. In particular an edge deleted from F can give **two
independent cells** even inside a free tree.

## 2. Split the constant without losing signs

Form a generic skew Tutte matrix S on the original vertices plus
one apex h_T per free tree. Its edges are free tree edges carrying x
and spokes with S[h_T,i] = d_i for i in T. Restrict rows to

    R = I union {h_T : T free}.

Each retained vertex column j is S[R,j] plus independent single
cells. The constant column, if present, is the sum of -S[R,h_T]
over all free trees plus independent cells on nonfree low rows.

Offer one token per skew column contribution and one unit-vector
token per independent cell, grouped by the actual column they
contribute to. Ignore scalar signs. The residual rank is the
maximum number of linearly independent tokens using at most one
per group.

For proof, expand any square minor by columns. Independent cells
have private variables, so their monomial identifies exactly
which ones were picked. The only remaining ambiguity is which
apex contributed to the constant. Group the spoke variables by
tree. Every selected apex row contributes degree one in its own
group, since no independent cell occupies an apex row. Choosing
the constant from tree T adds one more in that group, in a low
row. Thus different apex choices have different multidegrees
and cannot cancel. Within each choice the determinant retains
all signs. Consequently a minor survives exactly when some token
choice has nonzero determinant on those rows. Maximizing over
minors proves the assertion, including the case of no constant.

## 3. Deterministic implementation

Intersect the partition matroid of column groups with the vector
matroid of tokens, using shortest augmentations as in the
[matroid intersection notes](https://math.mit.edu/~goemans/18433S11/matroid-intersect-notes.pdf).
This use of independent cells is related to the mixed matrix rank
method of Murota, *Matrices and Matroids for Systems Analysis*,
section 4.2. The spoke multidegree argument is needed because the
apex choices themselves are not independent cells.

Reject duplicate unit vectors and project away their row coordinates.
The remaining test asks for full column rank of a rectangular
submatrix of S. Extend a nonsingular minor one prescribed column
at a time, trying each unused row. This works because eliminating
the current pivot rows leaves a nonzero residual in some unused
row exactly when the next column increases rank. For each square
test use [Cunningham, Theorem 20](https://coral.ise.lehigh.edu/wp-content/uploads/coralseminar/ipsem/matroid/cunningham.pdf#page=22)
via the perfect path-matching routine of [slotpivot.py](slotpivot.py).
This is the only skew identity test required. All ground sets and
oracle costs are polynomial. Add the edge contribution from step 1.

In the cut formulation of [densecut.md](densecut.md), suppose the
nonsingleton prefix rows are copies of these paired rows up to
nonzero row factors. Reject repeated copies and duplicate singleton
slots within an independence query, expand the singleton pivots,
then apply this oracle on all remaining slots. Intersect with
downstream linkability as there. This computes static transfer rank
under the stated pattern. It does not cover unrestricted internal
mixing, slot collisions or general Exact Matching.

## 4. An explicit integer alternative

In fact we can preserve **all minors of S simultaneously** with
polynomial bit length. Number original vertices i from 0 to n-1.
Give each forest edge magnitude one and each spoke at i magnitude

    4^(2 n^2 i + i^2 + 1),

with positive sign below the diagonal and negative above it, ordering
all apices last. This is only a specialization of S, not of M.

Any nonzero minor must be square separately in each connected
block and factors up to sign over those blocks. In one block the
apex row and column can contribute at most two spoke occurrences.
Their number is fixed. The exponent sum identifies the unordered
multiset including repeats, by recovering the sum of the indices
and their squares. For a fixed multiset there are at most two
assignments to the apex row and column. After each assignment the
remaining support is a subgraph of the bipartite double cover of
a tree, itself a forest, with at most one perfect matching.

Moreover both assignments, if feasible, use the same undirected
forest edge multiplicities. Their required degree at each vertex
is its row plus column incidence count minus the spoke occurrences
there. Leaf removal determines all edge multiplicities uniquely.
Thus setting forest magnitudes to one cannot merge distinct forest
monomials within a spoke multiset. Each coefficient after collecting
signs has absolute value at most two. A leading nonzero power of
four dominates all lower terms, proving the assertion.

Consequently ordinary exact elimination suffices in place of
path-matching. The entries have O(n^3) bits and fraction-free
elimination with primitive normalization has polynomial bit cost
by the minor bounds for Gaussian elimination. The implementation
offers this second test with `integer=True`.

## Reproduction

Run `python slotforest.py` beside treegap.py and slotpivot.py with
Python 3.10+ and NetworkX. The independent reference expands signed
minors of the original tied matrix as integer coefficient dictionaries,
keeping a greedy row basis. Tests cover every row and column choice
for graph atlas representatives on one through three vertices,
sampled restrictions through six vertices and full even paths up to
eight vertices. Both oracles are checked against the same exact
reference. These are regression checks, not formal verification.
