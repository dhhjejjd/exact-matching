# Primitive degree and diagonal motion for nested inverse blocks

Let A be the generic skew Tutte matrix of a simple graph G with
a perfect matching, over the rational function field K in independent
edge variables. Mark each variable by multiplying it by z raised
to its integer cost, obtaining A(z). Write B(z)=A(z)^{-1}.

**Theorem.** Suppose Y is contained in X. For the column space W(z)
of B(z)[X,Y], deterministic polynomial time suffices to compute the
degree of its primitive Plücker vector, also after multiplying its
rows by any specified powers of z. In particular one can decide

    W(z) = diag(z^p) W(1)

and find integer slopes p if possible. This extends the principal
case of [ratios.md](ratios.md) to nested sets without isotropy.
Binary integer costs are allowed. The same result holds if some
column basis J of the block lies in X, testable by ordinary ranks.

Here primitive means clearing denominators and removing the entire
polynomial gcd. Degree is then the maximum coordinate degree. For
ordinary rank r and primitive degree D, the constant row rank h
of [plucker.md](plucker.md) satisfies

    r + 1_{D>0} <= h <= r + D.

The upper bound is the projection argument there applied after
cancellation. Equality h=r means the generic r-plane lies in a
constant r-plane, exactly D=0. Thus D<=1 gives h exactly.
The diagonal case gives an exact basis even for large D by taking
ordinary row bases separately within equal slope groups, as in
[ratios.md §5](ratios.md).

## The common divisor

Choose r independent columns J contained in X. Put

    R = V minus J,     C = V minus X,     C contained in R,
    L = A[R,V],        F = A[R,C].

For U contained in X of size r use the unmarked coordinates

    M(U) = det A[R,V minus U].

After marking these represent W up to ordering signs by Jacobi.
Some M is nonzero, so L has full row rank and F full column rank.
All factor calculations below are in the **unmarked edge variables**.

Complete F to an invertible generic skew matrix H. Start with
A[R,R] and add as many new vertices as its nullity, adjacent only
to all of R minus C, using fresh independent variables. Indeed the
kernel injects into the coordinates R minus C by independence
of F. Generic new columns therefore pair nonsingularly with the
kernel, making the bordered matrix invertible. Equivalently, in
the kernel equations first pair with the old kernel to force the
new coordinates to vanish, then use the new equations. Nullity
is computed by maximum matching (generic skew rank is twice
matching size by principal minors and the Pfaffian expansion).
The columns of H on C are F with extra zero rows.

Factor Pf(A) and Pf(H) into the Pfaffians of their supported
components as in [pencil.md §4](pencil.md). Within each graph
these are distinct irreducibles. Shared components are identified
by vertex set because H induces the original graph on R and its
new vertices have fresh labels. Work at a prime P in this union,
over the local discrete valuation ring, with residue field k.
Write bars for reduction. Define

    W = left kernel of L-bar,    Z = right kernel of F-bar,
    m = dim W,                    n = dim Z.

Here W denotes a local kernel, distinct from W(z). Extend its
vectors by zero off R, and Z by zero off C. They belong to
the kernels of A-bar and H-bar respectively. Those ambient
kernels are zero or two-dimensional, with only simple positive
Smith orders because each determinant is a squared squarefree
Pfaffian and skew corank is even. The same simplicity holds for
L and F: a right inverse of L and a left inverse of the padded F
are obtained by selecting columns or rows of the ambient inverses,
which have at most simple poles. Removing the zero rows of padded
F preserves the left inverse property.

For an edge e occurring in P let kappa be the rank of the pairing

    W × Z -> k,     (w,v) -> w^T (partial F / partial x_e) v.

If either space is zero take kappa=0. Otherwise e belongs to both
graphs. The multiplicity of P in the gcd of all M(U) is

    m + n - kappa.                                           (1)

**Proof.** Change rows of L by an invertible local matrix so that
the last m rows reduce to a basis of left dependencies (the
corresponding row multipliers form that basis). Divide these
last rows by P to obtain T. Simple Smith orders ensure T has
full row rank modulo P. This extracts exactly m powers from
each full minor. The minimum valuation among remaining full
minors containing C is the valuation of the maximal-minor gcd
of T[:,C]. Indeed put these columns into Smith form. After
dividing out their elementary factors the independent reduced
columns can be extended with the other columns of T, since T
spans the entire row-coordinate module modulo P.

The positive Smith orders of T[:,C] are still simple: F is
an integral left multiple of this matrix, so compose with
the previous left inverse. Its maximal-minor valuation therefore
equals its reduced nullity. Only vectors in Z can survive. For a
divided row with multiplier w(t) (a local lift of w in the edge
variables), write w(t)^T F=P q. Differentiate in x_e, reduce
and apply to v in Z. The differentiated multiplier contributes
zero, leaving

    (partial P / partial x_e) q-bar v = w^T (partial F / partial x_e) v.

The scalar is nonzero since P depends linearly on x_e. Thus the
new rows remove exactly kappa dimensions. This proves (1).
Outside the union of the two prime lists both ranks stay full,
so there is no further factor. Adjoining auxiliary variables
does not change a gcd of old polynomials.

## Computing the pairing without symbolic identity tests

Fix a supported edge e=uv of the component P. In either ambient
matrix containing P, the reduced Pfaffian adjugate has rank two
and spans the kernel. Its uv entry is a signed derivative of the
full Pfaffian, nonzero modulo P. Projection to u,v is therefore
an isomorphism on this kernel.

For a kernel required to vanish outside a set S (R for A,
C for H), take the two-entry restrictions to u,v of adjugate
columns indexed outside S. The projected kernel we want is
their common alternating orthogonal complement in dimension
two. Indeed the reduced skew adjugate is a wedge of two vectors,
so a coordinate constraint is exactly this two-by-two determinant
test. The dimension is two minus the rank of the collected
directions. In dimension one, the single nonzero direction up
to scale is itself the desired line.

For shared P the derivative pairing is the ordinary alternating
form on those same two endpoints. Hence kappa=min(m,n) except
when m=n=1 and the lines coincide, in which case kappa=0.

Every tested entry is a signed deletion Pfaffian missing u or v.
It is independent of x_e, so zero and proportionality tests
modulo P are ordinary polynomial tests: no nonzero polynomial
independent of x_e can be divisible by P. Compare cross products
by factoring their deletion Pfaffians into supported components.
Include the signs from cofactors and from grouping vertices by
component in a fixed order. This works across the two graphs
because the auxiliary labels are disjoint and old induced edges
are identical. All tests require only polynomially many ordinary
matching calls. Comparing supports alone would not justify the
signed cross-product equality.

## Marking, degree and recognition

For testing slopes p, scale the rows by z^(-p_i). Compute the
global width (largest minus smallest degree) of all marked
M(U) shifted by minus the sum of p on U. As in
[plucker.md](plucker.md), optimize over even factors with tails
exactly R and all heads in C compulsory. Add p_i to the arc
cost at each used head i in X. This realizes the shift up to
a common constant. Cycle reversal preserves total cost and
head bonuses, so the [weighted even-factor algorithm](https://www.keisu.t.u-tokyo.ac.jp/data/2005/METR05-17.pdf)
applies. Odd cycle terms cancel in each determinant, and distinct
undirected multisets have distinct edge monomials.

Subtract from this width the sum over P of (1) times the
maximum minus minimum perfect matching cost of its component.
The result is exactly the shifted primitive degree. Indeed widths
add under products. Marking is an automorphism after adjoining
z and its inverse, so after dividing by the unmarked gcd no new
common nonunit factor can arise in the Laurent ring. Localizing
the edge variables to K only turns more primes into units.
Removing the residual common power of z then gives the claimed
degree. Auxiliary edges can be assigned zero cost.

To find candidate slopes, choose any basis I. For every feasible
exchange of i in I for x outside I, require

    p_x - p_i = min degree M(I-i+x) - min degree M(I).

These are necessary by the Plücker ratios. Solve on a spanning
forest and test the resulting shifted primitive degree for zero.
Free component offsets cannot affect this test: in the identity
chart on I each nonzero entry outside I corresponds to just
such an exchange. Zero degree is sufficient since the scaled
space is constant and specializes at 1 to W(1). This uses only
polynomially many optimizations and polynomial bit lengths.

## Checks and scope

[divisor.py](divisor.py) implements the red-blue case with given
independent J. It compares the formula to exact polynomial gcds
of signed determinants and checks motion against all basis
equations after exact division. The tests exercise all nine
possible nontrivial triples (m,n,kappa), including both line
outcomes. The practical LP routine in [pencil.py](pencil.py)
checks rational certificates but has no claimed polynomial
runtime. These finite checks are not formal verification.

The completion uses C contained in R. If no column basis lies
in X, the present proof need not apply. Even for nested sets,
positive degree above one does not by itself compute h.
General deterministic polynomial-time Exact Matching remains open here.
