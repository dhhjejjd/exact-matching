# Positive filters versus hitting a realized red count

[Universal Walsh filters](signblock.md) must handle every parity
pattern. Could correcting only the signs of actual target matchings
always take polynomially many Pfaffians? Even this weaker requirement
can be exponentially expensive. On the same graphs **one** signing
can keep every attainable count nonzero.

The distinction also affects universal lists. On a family with
$50m+2$ vertices we obtain the following bounds.

| Task | Number of evaluations |
|---|---:|
| Make every matching term at the given target positive by a real linear combination of signings | at least $(3/2)^m$ |
| Fixed signing list hitting every feasible edge deletion at that target | between $(3/2)^m$ and $O(m(3/2)^m)$ |
| Fixed list with positive integer edge weights, also allowing arbitrary recolorings and targets | polynomial in $m$, explicit |

The middle upper bound is existential. A hit means that the sum of
the signed terms is nonzero for **some** list member. Termwise
positivity is much stronger than a hit on one input.
[Pant and Singh, arXiv:2605.21077v3](https://arxiv.org/abs/2605.21077v3)
give exponential lower bounds for the Pfaffian number, where a linear
combination must reproduce the entire perfect-matching polynomial.
We use the same basic obstruction on the six permutations of order
three but allow arbitrary positive output coefficients, and impose
the condition only on one interior red count.

## 1. The graph and the slice

Take $m\ge2$ boards. Each is a complete bipartite graph on three
rows and three columns, numbered 0 through 2. Duplicate the three
edges from row 1, giving a blue and a red choice in each case. All
other edges are blue. Add vertices $p,q$, edge $pq$, and two arms per
board, from $p$ to column 0 and from $q$ to row 0. These edges are
blue. A matching uses $pq$ or the two arms of exactly one board,
by balance. In the latter mode restore the virtual assignment
$0\mapsto0$ on that board. All other boards admit all six permutations.
Every board independently has one red bit.

Split each vertex of degree $a$ into a path on $2a-1$ vertices, using
a separate odd port for each incident edge. Exactly one port must
be matched externally, with unique internal completion. Indeed
two consecutive externally used odd ports would leave an odd
interval. With $14m+1$ old edges and $6m+2$ old vertices this gives
$50m+2$ vertices. The result is simple, connected, bipartite,
subcubic and matching-covered. All old incidences are possible, and
the first and last port choices cover all internal path edges.
Red edges form an induced matching since ports are separated and have
only one external incidence.

Fix $k=\lfloor m/2\rfloor$. Every consistent list of at most $k$
edge decisions extends to the target. Here a decision forces or
forbids one edge, and consistency means ordinary feasibility. Keep
a witnessing hub mode and freeze every board touched by a decision,
at most one per decision. A hub path is already fixed by its mode.
The untouched boards can fill the remaining count since at most
$k$ bits were frozen and $m-k\ge k$. By the
[vertex grading argument](livefiber.md#4-algebraic-consequence)
the signed target polynomial in separate edge variables is irreducible.

## 2. Pair restrictions

Take mode $pq$ and fix any $k$ red boards. Each of the $6^m$
permutation words now represents a real target matching. Order the
hub vertices first, then the boards, within each board rows followed
by columns, keeping each port path contiguous. Matched internal
path edges have adjacent endpoints and introduce no crossings.
The Pfaffian sign is the product of the permutation signs times
$(-1)^m$, since each board contributes the fixed reversal factor
$(-1)^{\binom32}$. Additional edge signs factor over the boards.
A port path contributes a sign depending only on the chosen
incidence, which can be absorbed into that external edge.

On each board the six local signs have product $-1$. The three odd
permutations supply the minus sign, and every effective edge occurs
twice. A uniformly random unordered pair of distinct permutations
therefore has opposite signs with probability at least $5/15$.
Choose such pairs independently on the boards. On the resulting box
of $2^m$ matchings, the sum for a fixed signing vanishes if even one
local pair cancels. Thus a signing survives with probability at most
$(2/3)^m$.

A strictly positive linear combination on the target must have a
positive sum on **every** box. Fewer than $(3/2)^m$ signings leave
some box uncovered by the union bound. The coefficients of that
linear combination may have either sign.

Each box is itself realized by edge deletions. Remove the arms and
retain only the selected external links on each board. Two distinct
permutations of order three differ on a single alternating cycle, so
their union admits exactly those two choices. This proves the same
lower bound for a list fixed before deletion, even if it only needs
one nonzero answer per feasible deletion. It also applies to adaptive
queries in a black box that reveals only the coefficient, by following
the all-zero transcript and comparing with the empty graph. An
algorithm that sees the deleted edges does not have this restriction.

Even after $r\le k$ consistent decisions, the positivity bound remains
$(3/2)^{m-r-1}$. Use the completion in Section 1, freeze the bits
and the touched boards, and set aside the possible arm board. At
least $m-r-1$ independent full permutations remain.

## 3. The matching exponential rate for hitting

Choose a signing on each board whose unique negative permutation
is prescribed, relative to the determinant. Such a signing exists.
For example the matrix

~~~text
-1   1   1
 1  -1   1
 1   1   1
~~~

has determinant 4. Permuting columns and compensating odd permutations
by flipping one row moves the exceptional term anywhere. Give both
copies of an edge the same sign. Give all internal path edges positive
signs. For the arms set their product to the sign of the virtual
$0\mapsto0$ edge and give $pq$ positive sign. Replacing $pq$ and
the virtual link by the two arms has no sign cost. In our vertex
order the two new arcs are nested, and their crossings with all
other edges have the same total parity as the virtual link's.

Choose the exceptional permutation independently and uniformly on
each board. Every matching has expected sign $(2/3)^m$ after
removing the global sign. This holds for any deletions and coloring.
For a slice of size $L>0$, the signed sum has absolute value at most
$L$ and expectation $L(2/3)^m$ after the same correction. Hence it
is nonzero with probability at least $(2/3)^m$. There are only
$\exp(O(m))$ deletion, coloring and target choices. Taking
$O(m(3/2)^m)$ independent trials and applying a union bound proves
the claimed existence.

For the original undeleted graph, put the exceptional permutation
off the virtual link on every board. The full signed generating
polynomial after global correction is

$$
(1+z)^m\left(4^m+2m4^{m-1}\right).
$$

The unrestricted boards sum to 4 per bit and the arm board to 2.
Thus one explicit signing hits every red count here.

Finally, for arbitrary deletions and recolorings fix the hub mode.
The two hub paths are fixed. All remaining choices are products of
constant-size boards with at most twelve options each. Deletions
just rule out modes and local options. Even after recoloring, each
board's red span is bounded by an absolute constant. There are at
most $m+1$ modes and $O(m^2)$ directed local differences.
The [hidden product theorem](moveprice.md) gives one explicit
polynomial list using positive integer weights of polynomial bit
length. It need not know the board partition. At the successful
trial the least-weight matching at the target survives by itself.

## 4. Two other limits of sign correction

**Fixed alphabets.** For every fixed finite set of real edge weights,
including one that permits zeros, termwise positivity still requires
$\exp(\Omega(m))$ queries on the original slice, with the constant
depending on the alphabet. Use the same fixed-bit product domain.
A local six-tuple of signed weights has only a bounded number $T$
of possible types, since the board and its port paths have bounded
size. The hub contributes a separate scalar.

Draw disjoint ordered triples of boards uniformly without replacement
and stop when fewer than $4T$ boards remain. Conditional on the past,
the next triple has identical type with probability bounded below
by a positive constant depending only on $T$. For example the most
frequent type among $q\ge4T$ remaining boards occurs at least $q/T$
times. On each triple independently choose two distinct words
uniformly from the $6^3$ possibilities. For identical types, one
possible pair sums to zero. Take the three even permutations once
each versus the three odd permutations once each. Each side uses
all nine effective edges once and the permutation signs are opposite.
This identity still holds with zeros. Consequently each query has
an exponentially small chance to survive summation over the product
of the sampled pairs, fixing leftover coordinates arbitrarily. The
union bound applies again. This argument uses positivity on arbitrary
subsets. The triple restrictions need not be edge deletions.

**Additive labels.** Assign edges elements of any abelian group, and
predict the signed term of a matching from the sum of its labels.
On the $6^m$-word domain, if $B$ distinct sums occur, accuracy under
the uniform distribution is at most

$$
\frac12+\frac{\sqrt B}{2}\left(\frac{\sqrt{27}}6\right)^m .
$$

Indeed let $c_a$ be the signed count at label $a$. Use independent
uniform unit phases on the free generators of the finitely generated
label subgroup and independent uniform roots of unity of the
corresponding orders on the cyclic torsion generators. Orthogonality
gives $\sum_a c_a^2=\mathbb E|\sum_a c_a\chi(a)|^2$.
Each character evaluation factors as a product of order-three
determinants with unit-modulus entries, up to a global phase.
Hadamard bounds the squared modulus by $27^m$. The advantage over
one half is at most $\sum_a |c_a|/(2\cdot6^m)$, giving the formula
by Cauchy–Schwarz. Perfect prediction needs at least $(4/3)^m$
realized labels. For parity labels the squared bound improves
to $16^m$, since a signed order-three determinant has magnitude
at most 4. Perfect prediction then needs $(9/4)^m$ labels.

The same calculation on any $n$-by-$n$ bipartite target slice of
size $L>0$ gives advantage at most $\sqrt{B n^n}/(2L)$.
Mark red edges by an additional independent unit phase and extract
the target by Fourier averaging before applying Hadamard.
Recovering one nonzero label class requires much less than predicting
every sign.

## 5. Padding an arbitrary input

The exponential positivity requirement can also be imposed on
yes-instances by a linear-size transformation. Take a connected
matching-covered input with at least one edge. Use the hub construction
with $m$ at least the input vertex and edge counts combined. Make all
board edges blue and add the input as one more module. Its two arms
go to the ends of an arbitrary edge $e$ and together carry the red
count of $e$. Keep $e$ as well. Perform the port splits everywhere.
Parity forces both arms into one module whenever $pq$ is absent.
Restoring the virtual edge in that module gives the original input
matching with unchanged count. Conversely use $pq$ and any board
choices to lift a solution. The construction preserves bipartiteness
when applicable, and has an induced red matching after splitting.

On a yes-instance fix any input solution, use $pq$ and choose blue
copies throughout. This gives the same permutation domain and
positivity lower bound, now exponential in the entire output size.
If every consistent list of $r+1$ decisions on the input extends to
its target, every consistent list of $r$ output decisions also extends.
Keep a witnessing hub mode and board choices. For decisions at input
ports or links freeze the corresponding incidence of the projected
input witness, at most one per decision. If the arms enter the input,
also require $e$. A target completion of these requirements lifts
with the frozen mode and incidences. In particular one may first use
the [local extension reduction](livefiber.md) for any fixed radius.
The padding only transfers hardness of the **representation** on yes
instances. Algorithms are free to detect and remove the added boards.

## 6. Scope and checks

[signfiber.py](signfiber.py) enumerates all 512 local signings,
checks the fifteen pair restrictions, and independently enumerates
matchings of the expanded graphs with two and three boards. It checks
the signed polynomials, support and avoidability of every edge at the
target, all 36 exceptional choices on two boards, direct exact
Pfaffian values and padding with a four-vertex input. Run with [signhit.py](signhit.py) and
[moveprice.py](moveprice.py) beside it. There is no proof-assistant
formalization.

The product structure makes the unpadded board family tractable. The lower
bounds do not apply to algorithms choosing a signing after seeing a
deletion, nor to arbitrary nonzero coefficient tests on a single
instance. The issue for general Exact Matching remains finding a
deterministic way to retain at least one term.
