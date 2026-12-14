# Positive support tests from quadratic Pfaffian signs

An exact red count needs a zero test. In a signed Pfaffian, individual
matching terms at that count can cancel. We can change their magnitudes
if we make all their contributions strictly positive. This distinction
saves a factor per quadratic pair compared with expanding the exact sign.

## Support theorem

Use a skew adjacency matrix with a fixed sign per edge, red edges marked
by x. Fix a target k. Suppose the Pfaffian term sign of every perfect
matching M of count k is

    (-1)^[ c + L(M) + sum_{i=1}^h a_i(M) b_i(M) ],

where the forms are linear in the edge indicators over F2. Affine
constants in the products can be absorbed into c and L. The formula
need not hold at other counts.

**Claim.** One can decide the target with at most 3^h signed Pfaffian
coefficient queries and polynomial space. A witness takes polynomially
many repetitions with the same bound per test.

Write χ_u(M) for (-1)^u(M). Multiply the original signed term by

    (-1)^c χ_L(M) product_i (1 + χ_{a_i}(M) + χ_{b_i}(M)).

Each parenthesis is 3,1,1,-1 on 00,01,10,11 respectively. The result
for M is exactly 3 raised to the number of 00 pairs. Expanding the
product gives 3^h characters. Each is implemented by flipping edge
signs according to its linear form. Sum the indicated degree-k
coefficients over the integers. The total vanishes precisely for an
empty target. It is generally **not** the number of matchings.
All intermediate bit lengths are polynomial for polynomial-size
certificates. The same certificate works after deleting any edges,
so delete dispensable edges one at a time to recover a witness.

For example on edges 01,23,02,13 with 01 and 02 red, the natural
Pfaffian has coefficient 1-1 at count one. The positive test retains
both terms.

## Surface consequence

For a graph cellularly embedded in a closed orientable surface of
genus g, the test takes O*(3^g) deterministic time given the embedding.
Here O* hides polynomial factors. For the standard surface sign
identity see [Cimasoni and Reshetikhin, Theorems 4.1 and 5.1](https://arxiv.org/pdf/math-ph/0608070#page=14).
We use their Kasteleyn Pfaffian with a reference matching D. If no
perfect matching exists this is detected first by ordinary matching.
The relative term sign is a quadratic refinement of the intersection
form evaluated on the homology class of the symmetric difference
with D. In a symplectic basis its quadratic part is precisely the
sum of g coordinate products. Homology coordinates on differences
are affine edge parities. The orientation is obtained by solving
the face parity equations, and basis coordinates by cellular linear
algebra over F2. The refinement's linear part follows by evaluating
the surface formula on basis cycles. Alternatively a change of
orientation by a cocycle implements any homology character.
Thus the same queries test every count, including for subgraphs
obtained by edge deletion. The usual exact Fourier expansion has
4^g terms. The improvement here is for support only. We make no
priority claim about surface algorithms.

## An embedding-free certificate and a target-specific adjustment

For ordered vertices and positive upper-triangular signs, a matching's
sign exponent is the sum of x_e x_f over interleaving endpoint pairs
(a<c<b<d or c<a<d<b). This is the usual permutation sign: nesting
contributes two inversions and crossing contributes one. Work on the
affine F2 space given by odd degree at every vertex and red parity
k mod 2. Inconsistency certifies absence. Try both this quadratic and
its sum with

    sum_{red e < f} x_e x_f + binom(k,2)   (mod 2).

The added expression vanishes at the target because exactly k red
edges occur. It need not vanish on the whole parity space. Take
whichever polar matrix has smaller rank 2h after substitution of the
affine equations. Free variables can be chosen as edge indicators.

For clarity, if polar matrix R has entry R_ij = 1, subtract the
product of the linear forms given by rows i,j. Its polar matrix is
the sum of their two outer products in opposite orders. This clears
rows and columns i,j and takes the Schur complement of their
nonsingular 2 by 2 block, decreasing rank by two. Repeat until the
remainder is affine, then recover it on zero and unit vectors.
This gives the claimed certificate without listing any matching.
The resulting h depends on the representation and is not bounded
by the genus without using a surface certificate.

## Limits of unrestricted character filters

Let T_h be the smallest number of nonzero real Fourier coefficients
of a polynomial P on F2^(2h) having strictly the sign of (-1)^Q
everywhere, for Q the sum of h disjoint coordinate products.
This is a threshold density question. We give an elementary check
that T_1=3 and T_2=9. It applies to universal filters, not arbitrary
matching algorithms or filters on a smaller realized domain.

Let S be the Fourier support, s its size, and t_v the number of
unordered distinct pairs in S of difference v. For every nonzero v,

    s - t_v >= 2 T_(h-1).

Indeed write B for the nonsingular polar matrix of Q and choose d
with Bd=v. Split the domain by Q(x+d)+Q(x)=b for b=0,1.
On each such hyperplane the sign survives averaging P(x) with
(-1)^b P(x+d). This retains only frequencies u with u·d=b.
Restriction to the hyperplane identifies characters differing by v
up to sign. Its direction space is the polar orthogonal of d, with
radical precisely the span of d. Restrict further to an affine
complement of this radical. The remaining quadratic has rank 2h-2
and differs after a basis change from the standard form only by
an affine function. Such a change preserves threshold density.
Each side therefore needs at least T_(h-1) frequency classes. The
two sides together have at most s-t_v classes since v·d=0.

Starting at T_0=1 this excludes s<=2 for h=1. For h=2 summing the
inequality over the 15 nonzero differences gives
s - s(s-1)/30 >= 6, excluding s<=7. If s=8 then all t_v<=2 and
the deficits e_v=2-t_v sum to 2. Choose y with y·v=1 on every
deficient difference. This is possible since there are at most
two distinct nonzero vectors, independent if distinct. Now

    (sum_{u in S} (-1)^(y·u))^2
      = 8 + 2 sum_{v != 0} t_v (-1)^(y·v)
      = 4 - 2 sum_{v != 0} e_v (-1)^(y·v) = 8,

impossible for an integer square. The product construction attains
nine. This argument does not show T_h=3^h for larger h.

## Implementation and boundary

[signhit.py](signhit.py) implements the embedding-free version on
simple graphs. Each signed Pfaffian uses exact rational elimination
at a base larger than twice the maximum absolute coefficient.
Balanced digits give the indicated coefficient. The tests compare
480 scores with independent matching enumeration and check the
small Fourier support obstructions by enumerating frequency sets.
The code does not compute surface embeddings or implement the
surface certificate. There is no proof-assistant formalization.

Polynomial time follows when h is logarithmic. The unrestricted
case still needs a way to handle large rank or to exploit which
parity patterns actually occur.
