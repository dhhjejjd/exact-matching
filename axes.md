# Testing one arbitrary omitted row by splitting vertices

Use the notation of [pencil.md](pencil.md). G is a simple red-blue
graph on N vertices with a perfect matching. Write A=A0+A1 for
its generic skew Tutte matrix, A1 the red part, and K the field
of rational functions in the independent edge variables. Set

    T=A^{-1} A1,      W=span over K of T^j A^{-1} E_Y, j>=0,

where E_S consists of the coordinate columns indexed by S.
The deletion coefficient rank h(X,Y) is the dimension of the
projection of W to X. The full-row theorem computes dim W and
allows omission of any set of eligible vertices: a vertex is
eligible if its edges into V minus Y have at most one color.

**Theorem.** The rank h(V minus U,Y) is computable deterministically
in polynomial time if all but at most one member of U are eligible.
In particular we can test every single row for redundancy in an
arbitrary full-row instance. There are no restrictions on Y.

The main intermediate quantity is the dimension of an invariant
closure, computable for **every** S:

    f(S) = dim (W + span of T^j E_S for j>=0).

We give additional reductions for multiple mixed rows and a
six-vertex obstruction. Even knowing this entire set function
does not determine the projected ranks.

## 1. A single call on a larger graph

Replace every vertex u in S by two halves u0,u1 and a center
u*. Route each original edge to its own color half at each split
end. Add blue spokes from each center to its two halves. Call
the resulting graph H. An old perfect matching extends by matching
the unused half to its center. Put every center in Y', keep the
unsplit members of Y, and include both halves of each split
member of Y. Let U' consist of all triples. Every vertex in U'
is eligible: centers have blue spokes and halves only see their
own color outside Y'. Then

    f(S) = h_H(V(H) minus U',Y') + |S|.                      (1)

**Proof.** By the module argument of pencil.md, N-f(S) is the
degree of the gcd of full-row minors of

    [ t A - A1 | E_Y | A E_S ].

After eliminating the unit columns the rows are V minus Y.
For each split vertex the two columns t A[:,u]-A1[:,u] and
A[:,u] can be replaced by A0[:,u], A1[:,u] by a polynomial
unimodular operation: the coefficient matrix has determinant
t-(t-1)=1. Unsplit columns retain their pencil entries.

Now apply the same module calculation to the rank on the right
of (1). Eliminate Y' rows and remove the redundant pencil
columns for all omitted vertices as in Section 3 of pencil.md.
In particular the center columns are **unweighted**. This is
important even though the centers are also in Y'. If u was in
Y, its center column is now zero. Otherwise that column is
supported on the two half-rows, with independent nonzero
constant entries b0,b1 over the enlarged coefficient field.
Pivot it out, retaining the linear combination of rows with
multipliers (b1,-b0), which annihilates it. These operations
preserve the maximal-minor ideal since the pivot is a unit.

To track shared variables, denote these multipliers by r_ui,
using one for unsplit vertices and for missing rows. Multiply
each remaining half-column by its own r_ui. An old edge of
color i between u and v is thus scaled by r_ui r_vi in either
orientation, up to the original skew sign. Choose vertex
orders consistently, or orient original variables individually.
This is an invertible change of independent variables over the
field of spoke variables, including on edges with two split
ends. What remains is exactly the first reduced matrix up to
this change, so the gcd degrees agree. The graph order increased
by 2|S| and the number of omitted rows is 3|S|. The rank formula
in pencil.md now yields (1). Polynomial time uses its weighted
even-factor algorithm, not an enumeration of the powers of T.

## 2. From closure to projection

For any U we seek

    h(V minus U,Y) = dim(W + span E_U) - |U|.                 (2)

If S consists of eligible vertices then W + span E_S is invariant
under T by the eligibility argument in pencil.md. For one more
vertex d, its axis is already in that space exactly when
f(S+d)=f(S). Otherwise adding the axis increases the ordinary
dimension by one, regardless of its orbit size. This proves

    h(V minus (S+d),Y) = f(S) + min(1,f(S+d)-f(S)) - |S|-1.

This statement also covers d in Y. Testing every row separately
does not license simultaneous removal.

For larger U initialize S empty and D=U. Maintain invariance
of W + span E_S and use either move until neither applies.

* If d in D has f(S+d)-f(S) at most one, move it to S. A zero
  increase means membership. For a unit increase the axis alone
  fills the enlarged invariant span.
* If f(S union D) drops upon removing d in D, peel d out of D
  and count one independent dimension. Its axis cannot be in the
  invariant span of the rest, so this step preserves (2) after
  adding back the counted dimension.

With p peeled vertices the answer lies between

    f(S)+p-|U| + indicator(D nonempty)
    f(S)+p-|U| + min(|D|, f(S union D)-f(S)).

One can also take zero as a lower bound. If D is nonempty, each
remaining axis is outside the current invariant span, proving
the lower bound. In particular the answer is exact whenever
the moves exhaust D. This takes polynomially many calls to (1).

## 3. The entire closure profile can miss a dependency

Use vertices 0 through 5, Y={0}, and the following edges in
order, indexed from zero:

    01  02  04  05  12  14  15  23  25  34  45

Color indices {0,6,8,9} red in the first graph and {1,2,6,7,10}
in the second, all others blue. In both graphs

    f(empty)=3,    f(S)=6 for every nonempty S.

Yet deleting rows 1 and 2 gives rank **two** in the first and
**three** in the second.

Here are short certificates. With one input column and six
vertices, the deletion Pfaffians have degree at most two, so
dim W is at most three. Set the upper-triangular variable of
edge j to j+1 modulo 101. The determinant of A before reduction
modulo 101 at these values is 68644, a unit modulo 101. For
F=A^{-1} e_0 the six determinants of

    [ F, TF, T²F, e_i, T e_i, T² e_i ]   for i=0,...,5

are respectively

    94 97 18 73 21 90
    31 24 15 97 31 24

modulo 101. Nonvanishing proves both profile assertions over K.

For the projection the only possibly nonzero remaining rows are
3,4,5. In these rows the pairs of edge indices contributing to
the deletion Pfaffians are respectively

    (4,10) and (5,8)     |    (6,7)    |    (4,9) and (5,7).

In the first coloring only degrees zero and one occur, and rows
3 and 4 are independent. In the second, row 4 has only degree
two, and rows 3 and 5 have a nonzero minor in degrees zero and
one: its two products are distinct edge monomials. This proves
the separation without assuming sign agreement.

## Verification

[axes.py](axes.py) uses [pencil.py](pencil.py), with the same
distinction between the polynomial theorem and the practical
endpoint solver with an exponential fallback. It checks (1) and
the bounds against symbolic Krylov calculations, and the
one-mixed-row formula against independent deletion Pfaffians.
It includes the modular certificates and an additional four-vertex
example. Finite checks do not formally verify the theorem.
Arbitrary projected rank and general deterministic Exact Matching
remain open here.

