# How many labelings suffice for product weights?

This note gives a deterministic promise algorithm on general graphs,
a tight list-size bound in a fixed test model, and a barrier to using
the promise on all instances. It does not settle unrestricted Exact
Matching. Write n for the **total** number of vertices in this note.

## A sign-sensitive parameter

Fix a simple graph, red target k and signs on its skew adjacency matrix.
Use variables x for red count and t for an auxiliary integer edge weight.
The coefficient of x^k in its Pfaffian is the sum over feasible perfect
matchings of their signed weight monomials. Signs include the pairing
sign. In a bipartite graph with the usual block matrix this is the
determinant up to one common sign.

Between two feasible matchings split their symmetric difference into
alternating cycles. Call the exchange primitive if no nonempty proper
subset of those cycles has total red change zero. Count each primitive
exchange that reverses the matching sign once, identifying it by the two
sets of exchanged edges, unordered, ignoring common edges. Put

    B = sum over these directions of (s - 4),

where s is the number of vertices involved in that direction.
The sign ratio depends only on the exchanged edges. Indeed, simultaneously
reordering the vertices to group cycles and then common pairs changes
both terms by the same sign.

Equivalently these are the sign-changing edge directions of the convex
hull of feasible incidence vectors. Restricting to edges in the union of
the two matchings exposes just that segment for a primitive exchange.
Otherwise flipping a proper zero-change collection in both matchings
gives another decomposition of their midpoint, excluding adjacency.

## Reciprocal labels

Given a promised upper bound b on B, take a prime p with
n+b < p < 2(n+b) for n >= 2. Number vertices from 0 to n-1.
For each a from n to p-1 use distinct labels

    L_a(i) = (a-i)^(-1) mod p,      w_a(ij) = L_a(i) L_a(j).

Take ordinary integer products of least positive representatives.
Keep the skew signs fixed. If a target matching exists, at least one
of these trials gives a nonzero target coefficient.

**Proof.** For a direction with edge signs epsilon = +1 on one side
and -1 on the other, consider over the field of p elements

    R(z) = sum_ij epsilon_ij / ((z-i)(z-j)).

At a participating vertex i the residue is 1/(i-j) - 1/(i-h)
up to sign, nonzero since the two neighbors differ. On clearing the
s distinct factors the nonzero numerator has degree at most s-4.
Indeed the coefficients of z^(-2) and z^(-3) at infinity are the
signed sums of 1 and i+j, both zero by balance at every vertex.
Thus at most s-4 parameters give a tie even modulo p. The union
bound leaves a parameter avoiding every listed tie.

At that parameter take any two minimum-weight feasible matchings.
Partition their difference greedily into inclusion-minimal zero-red
collections of cycles. Flipping each collection alone remains feasible.
Each weight change is nonnegative and their sum is zero, so each is
zero. No such exchange can reverse sign. Thus all minimum terms have
one sign and their sum is nonzero in characteristic zero. No uniqueness
of a minimum is required. This proves the claim.

The trials need no list of directions. For polynomial b they take
deterministic polynomial time. Trial division finds p in polynomial time
in n+b. The degrees are at most n/2 in x and n(p-1)^2/2 in t.
For example interpolate on positive integer grids by exact rational
Pfaffian elimination. One can pivot on a nonzero entry, permute its
pair to the front, multiply by the signed pivot and recurse on the
skew Schur complement. A zero residual matrix of positive size gives
zero. Remaining entries are ratios of bordered principal Pfaffians to
the eliminated principal Pfaffian by block elimination, so their bit
lengths are polynomial by the matching expansion. Grid interpolation
also has polynomial bit cost. A nonzero trial permits witness recovery
by expanding at one vertex and retaining a nonzero residual coefficient.
Outside the promise a zero answer to every trial is inconclusive.

This is related to [deterministic vertex isolation](https://eccc.weizmann.ac.il/report/2017/127/).
Here only the sign on the optimal face must be constant.

## Sharp list size for a restricted test model

Consider bipartite graphs with fixed sides, n=2N and ordinary determinant
signs. Fix constants C >= 4 and D >= 2. A list is chosen before seeing
the graph, for given n and k. Each labeling injects each side separately
into the integers from 0 through floor(Cn)-1. For each labeling one may
use all polynomial exponents of total degree at most D in the two labels,
even jointly with separate variables. The test accepts if some target
coefficient is nonzero. The number measured is the number of labelings,
not the number of arithmetic operations. The upper bound uses one
exponent per labeling.

**Claim.** On B <= n the worst-case list size is Theta(n).
The upper bound follows above with b=n. For the lower bound we can even
require that the feasible family consists of independent binary choices
on vertex-disjoint cycles and fixed edges, that the target is linearly
far from both extrema, and that every matching of size up to
Theta(sqrt(n)) extends to a perfect matching.

**Proof.** Take the [signed cycle](README.md) with d=D-1, m rows
and labels in [0,L). Both m and L are constants. Its two matchings
have opposite signs and agree on all the specified moments, including
after arbitrary separate affine substitutions on the two sides.

Set q=floor(sqrt(N)/2), for sufficiently large N. Reserve a block A
of N-2q(q-1) rows and as many columns. Given at most floor(N/(4m))
labelings, assign one fresh cycle in A to each labeling. At each step
at least N/4 unused vertices remain on each side of A. Under that
labeling their labels have density at least 1/(8C) in the label range.
By the [finite Szemer茅di theorem](https://arxiv.org/abs/1301.4297)
each side contains a length-L arithmetic progression. Embed the cycle
using the two progressions as separate affine label maps. Make all
remaining vertices of A into fixed matched pairs. All edges inside A
are blue.

As in the earlier construction use a directed ring through A and q-1
other blocks, and a second ring through A and q+1 other blocks.
Each other block has q-1 rows and columns and **only one fixed internal
perfect matching** as its internal graph. Color these internal edges
blue on the first ring and red on the second. Each arc supplies a
complete bipartite graph from source rows to destination columns, red
on the first ring and blue on the second. Balance forces constant
flows u,v per ring in [0,q-1]. The red count is

    k + q u - (q+1) v,     k = (q+1)(q-1).

Thus only zero flows attain k. Each ring can separately carry q-1 units
by removing q-1 internal matching edges per participating block and
matching the exposed vertices along the arcs. This proves both distance
claims. For any nonempty row set meeting every block all columns are
neighbors. Otherwise an outgoing arc of its block support supplies q-1
neighbors beyond those certified by the internal matchings. Hall's
condition survives removal of the endpoints of any q-1 or fewer
matched edges.

At k the only primitive directions flip one cycle each, so B <= n.
For each labeling its assigned cycle cancels every term with its mate,
even if every allowed exponent is recorded at once. This proves the
linear lower bound. The argument concerns fixed lists. An algorithm
reading the graph can recognize these blocks and act differently.

## Why counting the directions alone cannot finish the problem

Even allowing arbitrary initial skew signs, B can be exponential.
Start with the all-blue complete bipartite graph K(3,3), k=0.
Replace each base edge by a chain of h diamonds. Each diamond consists
of two internally disjoint length-three paths with common terminals.
Consecutive diamonds are connected by one edge between consecutive
terminals, without identifying them. Only the outer terminals of the
chain are original vertices. The graph has 6+9(6h-2) vertices.

Fix one branch in every diamond. Lift each of the six base matchings
by using the chosen odd path (length 4h-1) on each selected chain,
matching consecutively starting at the first endpoint. On unselected
chains match the interior of that path consecutively, leaving the
two original endpoints for other chains. Pair the two interior vertices
of each unused branch together in both cases.

Any two lifted matchings differ on one cycle since any two distinct
permutations of three differ on a single nontrivial cycle. Their
sign ratio is the one for a skew signing on the base graph. Indeed
on an even alternating cycle it is minus the product of the directed
edge signs around the cycle, by ordering vertices in traversal order
and shifting by one place. Replace each chosen odd path by its directed
sign product, which changes sign under reversal. This gives precisely
the stated base signing. The six base terms cannot all agree in sign.
Up to a common sign they are determinant terms, whose six signs multiply
to -1 since every entry occurs twice and three permutations are odd.

Consequently each of the 2^(9h) assignments witnesses a negative
primitive direction. Each such direction reveals the chosen branches
on at least four whole chains, hence accounts for at most 2^(5h)
assignments. There are at least 2^(4h) directions, each with s > 4.
This example is easy to decide. It shows a limitation of B, not
a lower bound on the success of reciprocal tests.

## Verification

Run `python reciprocal.py` beside `check.py`. It checks small general
graphs by explicit Pfaffian terms and feasible recombinations, assigns
four disjoint moment cycles to sample labelings, and checks the lifted
sign argument for one diamond per chain under sample signs. The proofs
above are mathematical arguments, without a Lean formalization or
claim of priority.

