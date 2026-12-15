# Coupled cancellations on a graph of paired rows

The one-direction test of [onebalance.md](onebalance.md) does not
extend simply by separating matching-covered components. Even on
one such component, quadratically many different balance directions
can be necessary to pair the terms. Yet the following family has a
deterministic polynomial rank oracle for every subset of exits.

## Model and rank formula

In the two-layer model of [strands.md](strands.md), take isolated
channels indexed by the vertices of a simple undirected graph H on
1,...,q. Use the coefficient rows of

    P_i = c_i + sum_{j adjacent to i} a_ij z^(g_j),
    z^(g_i) P_i.

All directed coefficients and constants are independent variables
over Q, shared only between the two rows of their channel. Slots
0, g_i and g_i+g_j (one per edge) must be distinct. For instance
take g_i = 10q^3 + 4q^2 i + i^2. A pair sum determines the sum of
indices and the sum of squares by division with remainder, hence
the unordered pair. The large offset separates singles from pairs.

Write A for the directed variable adjacency matrix, C = diag(c),
and J for the vertex by edge matrix with column ij containing
a_ij at i and a_ji at j, zero elsewhere. With all slots present,

    M = [ c   A   0 ]
        [ 0   C   J ].

**Theorem.** Select low rows I and high rows K independently.
Let r be the bipartite matching number of the support of A[I,:].
Let b count tree components of H entirely inside I intersect K
that admit a perfect matching. Then the generic row rank is

    r + [r < |I|] + |K| - b.

Here components are taken in H before restricting the rows.
Thus ordinary matching and a component scan suffice, and greedy
rank increments give a basis. No bound on balance nullity is needed.

**Proof.** Independent cell variables give rank r by minor expansion.
The independent column c adds one dimension precisely when there
is room. The high rows are independent by C.

To lie in the low span, a combination of high rows must annihilate J.
Extend its coefficients by zero off K. On each edge they satisfy

    alpha_i a_ij = -alpha_j a_ji.

A nonzero value propagates to the whole component. A cycle would
force equality up to sign of two distinct monomials. Each tree
contained in K therefore supplies one possible direction alpha,
normalized at a root using only the a variables.

On such a tree T the vertex coordinates of this direction are
alpha_i c_i. They cannot belong to the span of the selected local
A rows unless those rows span the entire vertex block. Indeed any
nonzero right annihilator over the a field has nonzero pairing by
independence of the c variables. Other components cannot affect
this block. Thus all local low rows are necessary and A_T must be
invertible. On a tree a permutation cover consists of digons, so
this is equivalent to a perfect matching.

Conversely, on each counted tree put t = -A_T^(-1)c_T. The low
coefficients alpha_i t_i together with high coefficients alpha_i
give a dependence. Edge columns vanish by propagation, vertex j
gets alpha_j times (A_T t + c_T)_j, and the constant vanishes
because diag(alpha) A_T is skew-symmetric. Each direction therefore
works separately even with the shared constant slot. The intersection
has dimension b, proving the formula.

## A single component requiring many directions

Take the path 1,...,2k with q = 2k, k >= 2. Here g_i = q+i already
works because only adjacent sums occur. M is square of order 2q
and has rank 2q-1. Both kernels have full support. The left vector
is given above and a right vector in slot order is

    (1, (t_i)_i, (t_i t_j)_{ij in E}).

Each t_i is nonzero by independence of c and invertibility of A.
The adjugate is a nonzero outer product up to scale, so every
cofactor is nonzero. Every supported cell consequently extends
to a perfect matching. The support is connected via the constant
slot and the vertex slots. Even splitting each type as in
onebalance.md preserves this property here. Each cell becomes a
three-edge path with its middle edge used when the cell is absent,
and every cell can be omitted since every row has at least two choices.

The balance columns in onebalance.md have slot part e_b-e_a and
gap part f_(b-a). The latter is redundant by mapping the slots
0, g_i, g_i+g_j to 0, f_(g_i), f_(g_i)+f_(g_j), respectively.
The type graph on slots is connected with 3q-2 edges and 2q
vertices. Balance nullity is therefore q-1.

**Claim.** Pairing determinant terms with equal monomial and
opposite sign requires exactly k(k+1)/2 distinct differences of
high-type counts up to sign.

In any permutation term, low row r takes the constant and exactly
one high row s takes a vertex slot, necessarily g_s. All other
high rows take their edge toward s, uniquely by leaf removal.
The remaining low choices are a neighbor bijection from vertices
except r to vertices except s. Equal roots are impossible since
the remaining odd forest has no permutation cover. The bijection
is a directed path from s to r and digons elsewhere. Both exterior
intervals must have even size, which is sufficient as well. Thus
the smaller root is odd and the larger even. Each unordered pair
has exactly two terms, one per order.

Reversing the roots preserves the monomial. Along the path each
edge contributes both directed variables, one low and one high,
and the off-path choices stay fixed. The constants contribute
c_r c_s, distinguishing different unordered pairs. Since the
determinant vanishes by the rank formula, the two signs in each
pair must be opposite. The high constant-type difference is
e_r-e_s up to sign, distinguishing all k(k+1)/2 pairs. This proves
the claim. In particular no fixed nonzero direction pairs all terms.

**Extremality among trees.** On any tree with a perfect matching
on 2k vertices, the same root argument counts one direction per
unoriented path whose removal leaves a perfectly matched forest.
Indeed that forest has unique digons and the tree has unique routes
toward either root. Such paths are precisely the alternating paths
starting and ending with matched edges. To see necessity, combine
the exterior matching with alternate edges covering the path and
use uniqueness of the tree matching. Sufficiency follows by keeping
the exterior matching. Contract the k matched edges. For two distinct
end blocks the route in the contracted tree is unique, and the first
and last connecting edges determine the endpoints in the original
blocks. Thus there is at most one path per pair, plus k single-edge
paths. The path example attains this upper bound.

This is a lower bound on lists of individual pairing directions,
not on algorithms combining directions or working with a basis.
The formula assumes all slots and exactly the displayed coefficient
pattern. Arbitrary slot deletion, internal transfer and general
Exact Matching are outside the result.

## Checks

Run `python treegap.py` with NetworkX. The script compares modular
specializations with the formula on the nonempty graph atlas through
seven vertices, with full and sampled row sets. It separately expands
signed terms exactly for even paths through twelve vertices. The
specializations are regression tests only. The proof is on paper,
with no proof-assistant verification.
