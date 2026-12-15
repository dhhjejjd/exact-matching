# Signed Hall chains and the cost of preserving completions

For a Boolean matrix M, let P(X,B) be one if the row subset X
can be matched bijectively to the column subset B, zero otherwise.
Include the empty matching. Write P_m for the block with both sizes m.
Let h be the maximum length of a triangle of ones on the diagonal
and zeros strictly above it, after choosing and ordering rows and
columns. Equivalently, h is the uniquely restricted matching number
of the bipartite support graph. See [the earlier note](halltree.md#1-a-rectangle-theorem)
and [Golumbic, Hirst and Lewenstein](https://cris.haifa.ac.il/en/publications/uniquely-restricted-matchings/).

**Results.** Put r equal to the smaller matrix dimension. For h positive,
over every field,

    binom(h,m) <= rank P_m <= 1 + sum_{j=1}^{h-1} 2^{j-1} (r)_j,
    2^h        <= rank P   <= (r+1) times the same upper bound,

where (r)_j is a falling factorial. The upper exponents h-1 and h
are sharp for each fixed h in the worst case. In fact the lower
bounds survive changing every one to an arbitrary nonzero field element.
For h=0 only the empty pair survives.

On a supplied binary vertex tree of maximum colored cut height h,
we obtain all attainable red counts of perfect matchings and one
witness per count deterministically in **n^O(h+1)** time. This
improves the exponent in [halltree.md](halltree.md) by allowing
signed factors. It does not improve that note's disjoint rectangle
cover bound.

There is also a limit to this strategy. Even on a two-colored
complete graph at target n/4, every tree can be forced to have
a cut requiring **n^Omega(h)** actual representatives if they
must preserve each outside matching and the inside red count.
This remains true with every edge in some target solution.

## 1. Canceling the failed Hall tests

Discard isolated rows and columns. In P this only removes zero
rows and columns indexed by subsets touching them. Height stays
unchanged. Assume there is an edge. Write R,C for the remaining
shores. For a subset of either shore let its star consist of
the opposite vertices with no neighbor in the subset. Double
star is closure. The closed row sets form a lattice with bottom
empty, top R, meet intersection and join closure of union.
Star sends joins to intersections and sends meets to supersets
of unions of stars.

The height in strict steps is h. At each strict inclusion choose
a new row and a column seeing it but missing the previous closed
set, possible by closedness. This gives a triangle. Conversely
the closures of successive prefixes of triangle rows give strict
steps. The same argument bounds any greedy sequence of generators.

Fix equal sizes m. Put x(F)=|X intersect F| and b(D)=|B intersect D|.
Hall's condition is

    f(F) = x(F) + b(F*) <= m       for every closed F.

Indeed a violation leaves too few neighbors for X intersect F,
and closing a deficient subset of X preserves its nonneighbors.
The lattice identities give

    f(E meet F) + f(E join F) >= f(E) + f(F).

Let V consist of the closed sets violating Hall. Neither endpoint
is in V. We have the integer identity

    P(X,B) = sum over strict chains in V of (-1)^(number of members).    (1)

The empty chain counts once. When V is empty this suffices.
Otherwise choose a global maximizer L of f. For each F in V,
supermodularity gives f(F join L) >= f(F). Thus p(F)=F join L
is an increasing, extensive, idempotent self-map of V.
In a chain take the last F not fixed by p and toggle p(F)
immediately after it. All later members are fixed and contain
p(F), so this is legal and reversible. On chains entirely fixed
by p, toggle L at the beginning. This pairs every term with
one of opposite sign.

We can erase more terms. Set q(F)=(X intersect F)**. It is
increasing, contractive and idempotent. It preserves x(F)
and can only increase b(F*), so it too maps V into V.
In the sum (1), take the first nonfixed member F and toggle
q(F) immediately before it. Earlier members are fixed and
contained in q(F). The terms left use only q-fixed members.
In such a chain, x strictly increases from zero at every step.
Indeed equal counts at comparable members give identical
intersections with X and hence identical closures.

## 2. Separating rows and columns

For each strict chain of proper nonempty closed sets
F_1 < ... < F_l, take a coordinate for each list of positive
increments d_i at most |F_i minus F_{i-1}|, starting at F_0 empty.
Let a_i be the partial sums. Include the empty coordinate.

* The row entry is one exactly when every F_i is q-fixed and
  x(F_i)=a_i.
* The column entry is (-1)^l if every a_i+b(F_i*) exceeds m,
  and zero otherwise.

The dot product equals P_m by (1) with the second cancellation.
In particular reduction modulo two gives the exact Boolean
answer even when many bijections exist. We never take the
parity of the number of matchings.

To count coordinates, fix a row order. Starting at F_{i-1},
add the d_i-th row of F_i minus F_{i-1} and close. Greedily
add the first still missing row of F_i and close until F_i
is reached. Concatenate the words and mark their boundaries.
Every row increases the closure strictly. The last set is
proper, so the total length j is at most h-1, with distinct
rows. From a segmented word, closing each cumulative prefix
at a boundary recovers F_i. The position of the segment's
first row in the ordered difference then recovers d_i.
There are at most 2^{j-1} segmentations for j positive.
Transposing if needed proves the claimed bound. Separate m
blocks give the full bound. For construction on the original
row shore use its size in place of r.

For the universal lower bound restrict to the h triangle pairs.
Order the m-subsets on each side by increasing index sum,
breaking ties identically. Each matched row index is at least
its column index. Equal sums force identical subsets. The
submatrix is lower triangular with nonzero diagonal, even
after arbitrary nonzero reweighting on its support. Sum over m.

For sharpness take h disjoint complete bipartite blocks of
side s. A triangle uses at most one pair per block. A request
works exactly when the two occupancy vectors agree. Choosing
one subset per vector gives an identity of order (s+1)^h.
At m=hs/2 for even s it gives order Omega_h(s^{h-1}). For
example choose each of the first h-1 counts within s/(3h)
of s/2 and let the last absorb the difference. The support
lower bound follows again.

## 3. Colors and exact totals

The cut of a shore S has rows in S, columns (v,z) with v
outside and z a color bit, and ones for available edges.
A physical request uses at most one slot per outside vertex.
The matrix theorem also works on the larger domain.

For an untagged set Y of m outside vertices let Q(X,Y,k)
count assignments of k red and m-k blue tags to Y for which
the tagged request works. This counts feasible assignments,
each once regardless of how many bijections realize it.
Over the integers sum the column factors over assignments.
Thus the same row dimension suffices simultaneously for all k,
and positive entries are precisely the desired exact-count
support. For each chain process Y one vertex at a time,
skipping choices of isolated slots. Accumulate multiplicities
by red count and the l counts of chosen slots in F_i*.
Test the inequalities at the end and apply the sign.
This takes n^O(h+1) time with polynomial bit lengths.
Modulo two, two feasible assignments may cancel. For example
let two rows see both colors at both outside vertices and
ask for one red. The solver therefore keeps individual tagged
requests in its correctness argument.

## 4. A deterministic algorithm on a supplied tree

Use the maximum h over all node shores of a rooted binary
tree with one leaf per vertex. Enumerate closed sets by
successively intersecting with column zero sets, keeping
distinct sets. Each is generated by at most h rows. Each
intermediate family is a subfamily of the final one.
Enumerate chains by extending through proper supersets.
Section 2 bounds even the number of chains, by setting all
increments to one. Thus the row vectors are available in
n^O(h+1) time without listing requests.

Apply the basis principle of [Bodlaender, Cygan, Kratsch and
Nederlof](https://arxiv.org/abs/1211.1505) to the factors above.
At a fixed internal red count take a binary row basis of
the candidate vectors, retaining their original partial
matchings. Include the exposed size in each coordinate.
For any successful tagged request the corresponding column
has dot product one with a candidate. It must therefore
have dot product one with some retained candidate. For two
lists with separate requests take tensor products on both
sides. Their dot product is the conjunction.

Here are the join details, following [rowcover.md, Section 3](rowcover.md#3-implementing-an-arbitrary-binary-join).
Leaves start exposed. At a join first replace the left part
of a completing matching by a retained one, preserving the
outside matching and all tagged requests. Then replace the
right part, which preserves the new left internal edges.
It suffices to iterate over retained child pairs.

Fix such a pair with exposed sets U,V. Scan U in order.
For each u either skip it for the parent exterior or match
it to a still free v in V by an available color. After each
step reduce jointly the list of skipped rows and the list
of free V rows, using their respective child matrices.
In a successful continuation the first list requests exterior
slots. The second requests other exterior slots and possibly
slots at unprocessed U vertices. These requests are disjoint
and all unprocessed rows remain fixed. A joint replacement
therefore still permits completion with the same counts.
At the end pool both lists and reduce using the parent cut.
At the root only empty exposure works.

Each reduced table has at most a polynomial times the square
of the maximum feature dimension, since there are at most
two lists. Pair iteration, one-step branching, pooling and
binary elimination all have polynomial cost in this bound
and n. This proves the running time including witness recovery.

## 5. Changing the tree cannot always save the representatives

Consider any method storing actual internal matchings at a
shore S. For every target solution require that some stored
matching with the same internal red count can complete the
**same matching wholly outside S**, allowing all crossing
edges and their colors to be chosen again.

Let H be a multiple of five at least 2^19. There is a simple
graph D on H types of maximum degree 64 with an edge between
any two disjoint sets of H/5 types. Take 32 independent uniform
permutations, add their undirected edges and ignore loops
and duplicates. For fixed disjoint sets, a permutation misses
from the first to the second with probability at most
(1-1/5)^{H/5} by sampling without replacement. The union
bound is at most 3^H exp(-32H/25) < 1.

Replace each type by s vertices, where 32 divides s and s >= H.
Color the complete graph red within types and between adjacent
types, blue elsewhere. Put n=Hs and target k=n/4.
Every cut has height at most H, since rows of each type coincide.

Every tree has a shore S of size between n/3 and 2n/3,
by descending to a largest child while above 2n/3.
Put T equal to its complement. On each side at least 5H/21
types have at least s/8 vertices there, by summing sizes.
Choose

    q = floor(H/2^18)

pairs of such types (left in S, right in T), each pair
equal or adjacent. After each choice delete from both
pools all types within distance two of either endpoint.
A ball contains at most 1+64+64 times 63 = 4097 types.
Since 5/21 - 8194/2^18 > 1/5, each pool still has at least
H/5 types. Intersecting pools allow an equal pair, and
disjoint pools have an edge. This proves the selection.
The right types have pairwise disjoint closed neighborhoods.
In particular **any** row can serve at most one of those
types in red, even if the row is outside the chosen pairs.
The pairs also exhibit a triangle of length q.

Let e be the parity of |S|. Use vectors t with

    0 <= t_i <= s/8,      sum t_i = m = qs/16 + e.

There are at least (s/8)^floor(q/2) choices. Pair coordinates
to sum to s/8. For odd q set the leftover to s/16+e.
For even q add e to the required sum of just the last pair.
Expose t_i vertices at each end of pair i and match across
in red. The numbers W=|S|-m and W'=|T|-m are even and
at least n/4. Fix the internal red counts

    a = floor(W/4),       b = n/4 - m - a.

They are nonnegative and at most W/4 and W'/4 respectively,
since b = W'/4 - m/2 + (W/4-a) and m <= n/2^22+1.
To achieve either count, first take that many disjoint
within-type red edges. On W vertices the available capacity
is at least (W-H)/2, and likewise on W'. On the Z remaining
vertices of either side, Z >= n/8 and the blue minimum
degree is at least Z-65s > Z/2, giving a perfect matching.
Indeed two unmatched vertices in a maximum matching could
otherwise augment along a matched edge by their degree sum.
This constructs a solution for every vector. Also, any single
edge of the graph belongs to a target solution. Reserve it,
take k minus its color bit further within-type red edges
on n-2 vertices by the same capacity bound, then match the
remaining at least n/2-2 vertices in blue.

Now keep the outside matching for each vector and the inside
count a. Any stored completion must have exactly m crossing
edges and all must be red. Each of its exposed rows has at
most one possible right type. Thus the stored matching itself
determines t. No stored matching can serve two vectors.
This last argument is needed because an identity submatrix
alone does not exclude a different representative serving
many columns. Since s >= H, the bound is n^Omega(H) and
hence n^Omega(h) on every tree. For fixed H one may also
let s grow without bound.

This is a barrier for the stated preservation rule. The
graphs themselves have easy target solutions. An algorithm
free to change both sides of a completion need not incur
this cost.

## Verification

Run `python hallrank.py` with [halltree.py](halltree.py),
[rowcover.py](rowcover.py) and SymPy. The checker compares
integer products to permutations on all 512 Boolean matrices
of size three by three and 40 further seeded matrices, including
rectangular cases. It checks assignment sums, central block
identities, and the local disjoint-neighborhood argument on
a small cycle of types. On 100 seeded graphs it compares all
red counts with independent subset recursion and checks the
returned witnesses. The asymptotic bounds and the probabilistic
construction are hand proofs. There is no proof-assistant
verification or unrestricted polynomial-time algorithm here.
