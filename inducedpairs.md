# Representative pairs from an induced matching bound

Let M be a rank r matroid given by an independence oracle, and F
a simple graph on its ground set. Write s for the maximum size
of an induced matching in F. A list R contained in F represents
F if for **every** set W, some edge of F raises the rank of W by
two exactly when some edge of R does.

**Theorem.** One can compute such a list in deterministic
`2^r poly(input size)` time and oracle calls, without knowing s.
For r >= 2 set

    T(1,s) = T(r,0) = 0,
    T(r,s) = 1 + 2 T(r-1,s) + T(r,s-1).

The returned list has size at most

    2 T(r,s) (r-1 + 2^(r-1)).

If M is representable, even with no representation given,
a second bound on the same output is

    2 [binom(binom(r,2)+s,s) - 1] [r-1 + floor(r²/4)].

So for fixed s the size is polynomial in r in the representable
case. The running time still depends exponentially on r. For rank
below two return the empty list.

With a matrix in hand the usual exterior-square representative
family has size at most binom(r,2) with **no** restriction on F,
see [Fomin, Lokshtanov, Panolan and Saurabh](https://sites.cs.ucsb.edu/~daniello/papers/efficientRepSetJ.pdf).
Here the issue is access through the independence oracle. The
proof uses a graph of candidate edges, with no bound on the
number of parallel classes in any contraction.

## 1. Finding centers

Scan F in any order. The endpoints of earlier accepted edges,
called pivots, are centers. For the current edge xy let B consist
of all centers in the union of the two **closed** neighborhoods
of x and y in F. Accept xy as a pivot exactly when it raises the
rank of B by two. This takes a greedy basis of B and two insertions.
In particular, pivots have disjoint endpoints.

Fix any W and a successful edge xy. Write L = cl(W). At least
one final center in the two closed neighborhoods lies outside L.
Indeed, if all previous centers there were in L, then xy would
also raise the rank of B by two, making both endpoints centers.
This uses the fact that the rank gain can only increase on
shrinking the set being extended.

## 2. What to save within two steps of a center

For each center c take a basis of its closed neighborhood D
starting with c, which is a nonloop by the pivot test. Write d
for its size. Save the edges from c to the other basis elements.

Also consider the ordered edges ab with a a neighbor of c and
b outside D. Save a sublist meeting every product

    (ground set minus I) × (ground set minus J)

that this ordered list meets, for flats I,J with D contained in J.
The stored edges can then be used without orientation.

To see sufficiency, take the center c outside L found in Section 1.
Put K = cl(W + c). If any saved edge at c succeeds we are done.
Otherwise the basis spanning D lies in K, so D is contained in K.
Every vertex of D outside L is parallel to c modulo W.
A successful edge touching D must thus have one end a in D
outside L and its other end b outside K. In particular a cannot
be c, as all neighbors of c lie in K. The product for I=L, J=K
supplies a stored edge with the same properties. It raises rank
by two since the closure of W plus its first end is K.
This works even when the contraction has rank greater than two.

The second step matters. Over the binary field use vectors
`100,101,100,010,001` in order on names 0 through 4 and scan
edges 01,02,23. Only 01 is a pivot. For W consisting of name 4
the two edges touching centers fail and 23 succeeds.

### Computing the ordered sublist

Greedily accept ab if some such product contains it but no
earlier accepted pair. Start I at the closure of the empty set
and J at the closure of D. Prune when a belongs to I or b to J.
If an earlier pair uv is still in the product, branch on adding u
to I or v to J and closing. Otherwise accept. One branch stays
inside any witnessing flats containing the current spans. On a
rejection every allowed product containing the new pair already
has a retained witness.

All insertions on the first side are from D. A live search node
has first rank at most d-1 and second rank at most r-1, starting
at 0 and d. Thus live depth is at most r-2, with only one more
level for failed tests. If d=r, the sublist is empty.

For a size bound, route every accepted pair down a single common
binary tree. At a node take the first accepted pair in its current
product. Each later accepted pair there has witnessing flats for
its acceptance. Maintain that they contain the current spans.
They hit the first pair on at least one side, so route to that
child, breaking ties arbitrarily. The same depth bound gives
fewer than 2^(r-1) pairs per center. This counting tree need
not be constructed.

In a representation, choose linear forms vanishing on I and J
respectively and nonzero on the corresponding new endpoints.
Their product separates the new tensor from all earlier ones.
The first vector lies in the span of D and the second is taken
modulo that span. Hence the sublist has size at most d(r-d).

## 3. Counting pivots

Take the first pivot uv. Group later pivots by whether their B
contains u, otherwise v, otherwise neither. In the first group,
contract u. For each pivot the earlier neighboring centers within
its group, together with u, were a subset of its original B.
Hence its rank gain is still two in the contraction. The same
argument works for the second group with v. One can restrict the
graph in each group to the induced graph on its endpoints, with
matroid rank at most r-1. The last group has no endpoint in the
closed neighborhoods of u or v. Any induced matching there grows
by adding uv. This proves the recurrence, by applying the argument
to sequences satisfying the acceptance tests. In particular
T is at most 3^(r+s), and for fixed r it is polynomial in s.

For a representation put a graph on the pivots, joining two
when some endpoint of one is adjacent in F to an endpoint of
the other. Its independence number is at most s. Within a clique
the wedge of each pivot is independent of the preceding wedges.
Indeed the quotient by the span of B kills at least one endpoint
of every earlier clique member, and the current two vectors
remain independent. Clique size is at most binom(r,2). The
elementary two-color Ramsey bound gives fewer than
binom(binom(r,2)+s,s) pivots. Multiplying by two centers per
pivot and the costs in Section 2 proves both list bounds.

## 4. Colored pairs and Exact Matching

Given p edge lists on an oracle matroid, seek one edge per list
with 2p distinct, jointly independent endpoints. Reject if rank
is too small and otherwise truncate to rank 2p. Reduce each list
separately, then enumerate the Cartesian product and test the
endpoints. Replacing edges of a solution successively is valid
since the theorem works for every set of other endpoints.
With s the maximum induced matching number of a **single** list
this gives deterministic time

    2^O(p(p+s)) poly(input size),

and for representable matroids also
`(p+2)^O(p(s+1)) poly(input size)`.
The empty choice works for p=0.

Now let H consist of the unmarked edges on an even number of
vertices and require the chosen pairs to extend to a perfect
matching using H. Put 2h = |V| - 2 nu(H), and b = p-h.
Negative b is impossible. At b=0 use the exposure matroid from
[repairpairs.md, Section 1](repairpairs.md). Here X is independent
exactly when deleting X preserves the maximum matching size.
The matroid is representable by the Gallai–Edmonds decomposition
and duality for transversal matroids. Ordinary matching supplies
all oracle calls and the final witness.

For b>0 use [the exceptional-edge enumeration, Section 5](repairpairs.md#5-above-the-deficiency-bound).
It pins at most 3b edges and closes whole remaining parts by
unmarked matching. Each surviving list is restricted to an
**induced** subgraph, so the bound s persists. With input length N
the resulting decision and recovery time is

    (p+2)^O(p(s+1)) N^O(b+1).

This is fixed-parameter tractable in p,s for each constant excess.
Taking p copies of the red list gives Exact Matching. At equality
with a single repeated list, ordinary minimum-cost matching already
suffices. The extra content there is simultaneous representation
and the ability to handle different lists.

**One unrestricted list type.** In the graph application s may
ignore any one list repeated arbitrarily often. At equality
compress and enumerate just the other slots. For each choice
of distinct independent endpoints remove them. If q copies of
the unrestricted list remain, the new deficiency is exactly 2q,
since the matching number was preserved. Minimize the marked
count in a perfect matching using H and this last list. Every
perfect matching costs at least q, so accept exactly at minimum
q. On overlaps with H one can always use the unmarked copy for
this minimization. The representative guarantee applies with
the unrestricted choices held fixed during replacements. Above
equality the remaining copies are still identical after pinning
and restricting vertices. Thus the same time bound works, with
p still counting **all** slots.

### Many failing classes, with every marked edge usable

Take m >= 2, columns x_i,y_i for i=1,...,m and two more columns
w,z. In H give each private row a_i neighbors x_i,y_i,w.
Add m-2 public rows adjacent to every x_i. The two lists are

    x_i y_j for i <= j,
    zw and all zx_i.

H has deficiency four by counting rows and saturating them.
Both lists have induced matching number one. Fixing zw, exactly
the off-diagonal choices work. Losing both columns of one index
strands its private row. Losing x_i and y_j for different indices
allows every private row except row j to use its y column, row j
to use x_j, and the public rows to take the remaining x columns.
Thus the m diagonal pairs belong to m different failing nonloop
classes. Indeed any two columns from distinct indices can be
exposed by matching each affected private row to its surviving
column and the other private rows to their y columns.
The triangles on a_i,x_i,y_i also satisfy the pairwise deletion
test of [repairpairs.md](repairpairs.md), using zw and matching
the remaining rows. Yet every diagonal pair works with zx_k for
any k different from i, by sending a_i to w. All listed edges
are live. The first list also has arbitrarily long triangular
patterns of the kind excluded in [switchslot.md](switchslot.md),
by reversing the diagonal order.

## 5. Limits

* For an arbitrary oracle matroid the s dependence cannot simply
  be removed. Take s disjoint pairs e_i and another s disjoint
  pairs W_i, all on distinct elements, with s >= 2. Make every
  four-set a basis except W_i union e_j for i different from j.
  This defines a rank-four matroid. Forbidden sets meet in at
  most two elements, so among two or more one-element exchanges
  from a basis at most one is forbidden, and a unique exchange
  into another basis works automatically. Context W_i forces e_i.
  Thus all s edges can be necessary. This argument gives no such
  lower bound for representable matroids.
* Even at b=1 the graph problem need not admit bounded sublists
  preserving all outside choices. Take H to be two isolated
  vertices a,b and m disjoint edges u_i v_i. Use lists a u_i
  and b v_i. Both are stars. A pair of choices works exactly
  when the indices agree, so all m edges in each list are needed.
  Pinning before compression avoids this obstruction.
* Neither the rank nor the induced matching number nor the excess
  is bounded in general. The proof concerns existence of actual
  matchings. It does not deduce nonvanishing of a specialized
  signed coefficient from its support.

## Checks

Run `python inducedpairs.py` with NetworkX and
[repairpairs.py](repairpairs.py) alongside it. The checker compares
all small independent contexts in seeded binary and Vámos instances,
tests the rank-four lower bound, the second-hop example, the two
stars and the live half-graph, and compares matching answers with
a separate vertex recursion on all three-state edge assignments
on four vertices and on seeded overlapping lists. It validates
returned witnesses and checks the unrestricted tail separately
at equality. These are finite checks of a hand proof.
There is no proof-assistant verification.
