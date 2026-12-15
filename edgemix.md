# Arbitrary linear mixing of the edge slots

The distinct pair-sum assumption in [slotforest.md](slotforest.md)
can be dropped. In fact the edge columns can undergo **any fixed
rational linear map**, including one of deficient rank. Cancellation
between different edge choices cannot destroy the entire determinant
when a regular choice exists. This statement is about nonvanishing,
not preservation of individual coefficients.

## Theorem

For a simple graph let A have independent variables a_ij in both
directions of each edge, c an independent column, C = diag(c), and
J the matrix with edge column ij containing a_ij at i and a_ji at j
and zero elsewhere. Use the rational function field over Q. Compare

    M = [ c   A   0 ]        N = [ c   A    0 ]
        [ 0   C   J ]            [ 0   C   JD ]

for any rational D with one row per edge. Select arbitrary low and
high rows, vertex columns, optionally the constant, and p mixed
columns to form a square submatrix of N. Restrict D to those p
columns throughout.

**The minor is nonzero if and only if** some p-element edge set B
has det D[B,:] nonzero and replacing the mixed columns by the
original B columns gives a nonzero minor of M.

The forward direction is Cauchy–Binet. For the converse fix such
a B. Call its original square matrix the witness. Write m for its
order. The empty minor has determinant one.

### 1. Without the constant

Expand in the c variables. A monomial specifies the high rows
assigned to their own vertex columns. Its coefficient up to sign
is the product of the remaining low adjacency determinant and the
remaining high edge determinant. For the latter, expansion of JD
over edge sets cannot cancel across sets. Every directed variable
identifies its edge, so distinct sets have disjoint monomials.
Thus a surviving witness coefficient still survives after mixing.
This also proves the claim for full column independence by taking
a suitable row minor.

### 2. Normalize a hypothetical kernel

Now include the constant. By step 1 deleting it leaves independent
columns. If N's selected minor were singular there would be a right
kernel vector with constant coordinate one. Denote vertex coordinates
by t_i (zero for omitted vertices), mixed coordinates by y, and put

    w = Dy.

Use w_B as coordinates instead of y since D[B,:] is invertible.
Let z count zero coordinates among the **selected** vertex slots
and w_B together. Call the other slots and the constant active.
All w_e are rational linear forms in w_B.

For fixed t,w the equations are linear in the original parameters.
At index i they are, when the respective rows were selected,

    c_i + sum_j a_ij t_j = 0,
    c_i t_i + sum_j a_ij w_ij = 0,

where sums run over neighbors. Parameter sets at different indices
are disjoint. Every low equation has a pivot. A high equation
adds no pivot exactly in either of two cases:

* i belongs to Z: t_i = 0 and every incident w_ij = 0.
* i belongs to P: t_i is nonzero, the low row is present, and
  w_ij = t_i t_j for every neighbor j.

Only selected high rows are counted. Hence if d is the transcendence
degree of (t,w) over Q, then

    d >= m - |Z| - |P|.                                      (1)

Indeed the parameters are algebraically independent. Over Q(t,w)
the displayed system solves for that many of them in terms of the
others. Adjoining the coordinates must supply at least the lost
transcendence degree.

### 3. Count the product constraints

Form a graph on P and all its neighbors with nonzero t, using
the edges incident to P with both ends nonzero. Include isolated
vertices of P. A component is full if entirely in P, partial
otherwise. Let b count full tree components.

On a full component T all neighbors outside it have t zero.
The low equations give c_T = -A_T t_T. Thus A_T is invertible,
since otherwise a nonzero left null vector over Q(a) would give
a relation on the independent c_T. Consequently the t coordinates
of **all** full components together are algebraically independent
over Q(a), by the invertible block transformation.

Each full edge gives w_ij = t_i t_j. These products are distinct
monomials in independent coordinates, hence linearly independent
over Q. Therefore their linear forms in w_B, even after dropping
the z-related zero coordinates, are linearly independent. We can
solve for one surviving w_B coordinate per full edge using the full
vertex coordinates and remaining w_B coordinates.

Next in each partial component keep one vertex outside P as root.
Along a spanning tree recover each child by dividing the edge
form w_ij by the parent's nonzero t. This saves at least as many
coordinates as there are P vertices in that component. Each full
component had at least as many edges as vertices, except for a
deficit of one per tree. Starting with m-1-z coordinates gives

    d <= m - 1 - z - |P| + b.                                (2)

Combining (1) and (2) yields |Z| + b >= z + 1.

### 4. Return to the original witness

Delete the z inactive columns from the witness. Each Z row on the
high side is now zero. Each full tree T also supplies a dependence.
Choose a nonzero alpha annihilating the local J_T on the left,
possible because a tree has one fewer edge than vertices. Then
diag(alpha) A_T is skew. Use coefficients alpha_i t_i on low
rows and alpha_i on high rows of T.

The constant vanishes by skewness and c_T = -A_T t_T. The same
identity kills the vertex columns inside T, and no active vertex
outside T is adjacent to it. An active edge of B incident to T
has w_ij nonzero, so its other endpoint has nonzero t and belongs
to T. Thus the edge columns vanish by the choice of alpha as well.

These relations have disjoint row supports, giving at least z+1
independent left relations. Deleting z columns from an invertible
square matrix gives left nullity exactly z. This contradiction
proves the theorem.

## Algorithm and scope

For any row restriction intersect the column matroid of M with
the row matroid of the block diagonal map having identity on the
retained ordinary slots and D on the edges. Omit unavailable ordinary
slots. The common independent size is the rank of N: for a chosen
independent set extend the associated independent rows of D to a
nonsingular square minor by selecting mixed columns, and choose
witness rows in M. Apply the theorem. The reverse inequality follows
by expansion. Use [slotforest.py](slotforest.py) for the first oracle,
rational elimination for the second and standard
[matroid intersection](https://math.mit.edu/~goemans/18433S11/matroid-intersect-notes.pdf).
This gives deterministic polynomial time, including arbitrary
column restrictions by restricting D first.

For paired polynomials P_i and z^(g_i) P_i of [treegap.md](treegap.md)
take D to group edges by the value g_i+g_j. Each row has a single
one in its sum column. The gaps must still be distinct positive
integers with the pair slots disjoint from the vertex slots. There
is no bound on the number or size of collision classes. The same
cut application as in slotforest.md now works under this weaker
promise. The argument uses the independent constant in every low
row and does not handle mixing between vertex and edge slots or
general Exact Matching.

Run `python edgemix.py` beside slotforest.py and slotpivot.py with
NetworkX. The reference expands actual signed minors after mixing
over the integers. It compares 1,880 cases on graph atlas representatives
through five vertices, including grouping maps and signed maps.
This is a finite regression check, with no proof-assistant verification.
