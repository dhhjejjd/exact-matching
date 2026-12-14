# Quadratic margins for Exact Matching with bounded cycle changes

Let G be a general undirected graph with integer edge weights and at
least one perfect matching. Write w(M) for the sum on a matching, a
and b for the minimum and maximum perfect matching sums, and W for
the set of all attainable sums. Assume a supplied integer D >= 1
bounds the absolute change from flipping any single alternating cycle
in a perfect matching. Red counts use weights 0 and 1.

**Theorem.** From any minimum and maximum perfect matchings one can
compute a period 1 <= d <= D such that

    a + 320 D² <= k <= b - 320 D²
    implies  k in W  iff  k mod d belongs to W mod d.

Only residues occurring somewhere in W are used. The quadratic order
of the margin is necessary in general. For an arbitrary target there
is a deterministic decision and witness algorithm in N^O(D²) time,
where N is input size. It does not require a list of attainable
residues. The exponent depends on D.

The [bounded-change note of fermionoid](https://github.com/fermionoid/deterministic-exact-matching/blob/f4415710f37af6d8bd70701f72655bafcb6008f6/research/bounded-change.md)
already gives polynomial time for fixed D via endpoint searches using
divisibility covers. Here we get a period at most D and a quadratic
search depth by controlling how much of a chosen set of disjoint cycles
a residue representative must disturb. The endpoint subroutine is
[El Maalouly, Haslebacher, Taubner and Wulf, Theorem 9](https://arxiv.org/pdf/2506.22619#page=8).
No priority claim is made.

## 1. Keeping disjoint cycles available

Fix extremizers A,B of weights a,b. The cycles of their symmetric
difference can be flipped independently from A. Their gains are
nonnegative by minimality and sum to b-a. Ignore the zero gains.

Take any subcollection of positive gains divisible by d, retaining
the corresponding cycles. Let U be the union of A and the B edges
on these cycles. The perfect matchings supported by U are exactly
the independent choices of sides on the retained cycles, with A fixed
elsewhere. Call them corners.

**Lemma.** For any attainable residue modulo d there is a representative
Y of weight in [a,a+(d-1)D] that agrees with A on every retained cycle
except for cycles of total gain at most 2(d-1)D.

Choose Y of this residue minimizing the number of its edges outside U.
A retained cycle is intact if Y contains one of its full sides. Reset
every intact cycle to A. This preserves both the residue and the
minimum outside count. Call the other retained cycles broken.

Compare Y with any corner F. At most d-1 cycles of the symmetric
difference can contain edges outside U. Otherwise among d such cycles,
the d+1 prefix sums of their signed changes from Y toward F repeat
modulo d. Flipping the intervening nonempty group preserves the residue
and strictly reduces the outside count, since F adds no outside edge.

For F=A every difference cycle uses an outside edge. Indeed the only
cycles in U are the retained cycles, and an entire difference cycle
there would have been intact and reset. The same holds for the corner
F obtained by switching just the broken cycles from A. Thus

    a <= w(Y) <= a+(d-1)D,
    sum of broken gains = w(F)-a <= 2(d-1)D.

In particular fewer than 2D retained cycles are broken. For the second
comparison one can equally compare against the fixed corner switching
all retained cycles, ignoring the complete intact cycles in that
difference. It suffices to have the change bound for comparisons with
A and this latter corner.

## 2. A subset-sum lemma

We give details to keep the dependence on D explicit. All items below
are positive integers, and repeated items have separate identities.

**Progression.** Any 100R items at most R have subset sums containing
an arithmetic progression of R steps (R+1 terms) with step at most R.

Start at r=R. While some integer q in [2,r] divides all but fewer
than 16r current items, discard the exceptions, divide by q and set
r=floor(r/q). Fewer than 32R items are lost by geometric decrease.
The accumulated divisor times the final r is at most R. It suffices
to find R steps of size at most r in the remaining scaled multiset.

Write m for its size and T for its sum. Color each item independently
red or blue with equal probability. There exists a coloring with at
least r red nonmultiples of each q in [2,r], and blue count and blue
sum at least m/3 and T/3. Indeed for l >= 16r nonmultiples the red
count has mean l/2 and variance l/4. Chebyshev bounds the failure
probability by 64/(49l) <= 4/(49r). The two blue failure probabilities
are at most 9/m and 9r/T, since the sum of squared items is at most rT.
Their union with the divisor failures has probability less than one
using m >= 68R and T >= m. This coloring is only for the proof.

Red subset sums occupy every residue modulo every x in [1,r].
Start with the set {0} modulo x. Until full, its translation stabilizer
is a proper subgroup consisting of multiples of some q dividing x,
q >= 2. Choose an unused red nonmultiple of q and add its translate
to the set by union. The size strictly increases. Fewer than r earlier
choices have been made whenever another is needed. This argument uses
at most x-1 items for each individual modulus.

Now include the heavier half of the blue items (round up), one at a
time. Each item x increases the number of subset sums by at least x,
by shifting the largest member of each residue class modulo x.
There are now at least T/6 sums. At least 6R blue items remain.
If there were no progression as claimed, every run of consecutive
terms of step x in the current sums would have at most R members.
Adding the next x extends each such run by one new value. Thus the
number of sums grows by a factor at least 1+1/R each time, yielding
at least 64T/6 sums, impossible in [0,T]. This proves the progression
claim after scaling back.

**Interval.** Suppose there are at least 100R items at most R, and
for each q in [2,R] at least 102R items are not divisible by q.
For total sum T all integers in [101R²,T-101R²] are subset sums.

Use 100R items for a progression u,u+q,...,u+Rq as above. From the
remaining items pick a common batch of at most q-1 items covering
every residue modulo q by subset sums, using the stabilizer argument
(the empty batch suffices at q=1). Each representative is at most
(q-1)R. Thus every integer from u+(q-1)R through u+Rq can be made
by adding a representative to a progression term. This interval has
width R. Each further item extends the interval by its own size.
The progression items and batch together weigh at most 101R², proving
the stated bound at both ends.

## 3. Choosing the modulus before the representative

Set d=1 and start with all positive gains. Put R=floor(D/d).
If some q in [2,R] has

    sum of retained gains not divisible by d q < 2(d-1)D + 102 R D,

discard those gains, replace d by d q and repeat with the new R.
Stop when no such q exists. Every retained gain is divisible by d.
Over the discarding steps the old d values sum to at most D and the
old R values to at most 2D. Thus less than or equal to 206D² total
gain is discarded.

For k in the stated interior and of an attainable residue choose Y by
Section 1. The intact gains total S >= b-a-208D². At most 2(d-1)D
mass was broken, so for each q in [2,R] there remains at least 102RD
mass of nonmultiples of q after testing divisibility on the scaled
items (mass measured in original units). Each item weighs at most D
before scaling. Hence the intact gains divided by d satisfy the
nonmultiple condition. There are at least 100R items even for R=1,
since b-a >= 640D².

With y=w(Y), we have

    k-y >= 319D²,           S-(k-y) >= 112D².

Both margins exceed 101dR², and k-y is divisible by d. Apply the
interval lemma and switch the resulting subset of intact cycles
from Y to reach k. Necessity of the residue condition is immediate.

## 4. Obtaining a witness without an oracle for residues

Reject if there is no perfect matching or k is outside [a,b].
An attainable integer within h of the minimum is among the first
h+1 distinct weights. By the cited Theorem 9, trying all partial
matchings of at most 2h forced edges and minimizing the completion
finds it. Negation handles the maximum. This settles the two margins
with h <= 320D².

In the interior enumerate the possible broken retained sets of size
at most floor(2(d-1)D/d). For each guess fix the A sides of all other
retained cycles by deleting their vertices and accounting for that
fixed weight. A remains a minimum completion. Apply the same endpoint
search with h=(d-1)D. For each returned weight y within that distance
of a and congruent to k, use ordinary subset-sum dynamic programming
on the fixed cycles to try to add k-y. Restore the chosen sides and
return the resulting matching on success.

For the correct guess the search finds the weight of the representative
from Section 1, even if it finds a different completion. The fixed
cycles remain available for that completion. The dynamic program has
sum range at most nD for n vertices. This gives the claimed deterministic
time, with no random choices in the implementation. If d=1 the interior
is filled directly by flips from A, and for that positive conclusion
one need only bound the observed A-to-B gains.

## 5. The quadratic margin cannot in general be subquadratic

For D >= 3 take D disjoint cycles with options 0,D and D more with
options 0,D-1 (alternate red and blue edges on cycles of lengths 2D
and 2(D-1)). The extremes are 0 and D(2D-1). The integer

    k = D(D-1)-D-(D-1)

is missing. Any expression iD+j(D-1)=k with i,j nonnegative would
require j congruent to D-1 modulo D, already too large. Yet every
residue modulo each d <= D is attained: the two generators are
coprime and their coefficients may be reduced modulo d. Thus no
choice of period up to D can give the stated residue characterization
with an o(D²) margin. This is not a runtime lower bound.

## Verification and scope

With NetworkX 3.x installed run `python check_integer.py`.
The reference implementation in [integer.py](integer.py) expects
simple graphs, integer vertex IDs and an input promise D. It does
not verify that promise. Large endpoint searches can be impractical.
The tests compare with direct enumeration, check the disruption bound
for multiple moduli, stress pruned multisets and recover two interior
targets on 8,000 vertices. The proof is not Lean-formalized.
Unrestricted Exact Matching remains outside the polynomial-time claim.

