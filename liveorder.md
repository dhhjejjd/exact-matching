# A global perturbation that detects a locally invisible target

The [local extension reduction](livefiber.md) makes every compatible
bounded list of decisions possible at the target on yes-instances.
This rules out inactive edges and makes the target polynomial
irreducible. Does this repair the high-order cancellations of
[jetorder](jetorder.md)?

**Result.** For every fixed r≥1 there are simple connected subcubic
matching-covered bipartite graphs with red edges an induced matching,
with the following features at once.

1. Every consistent list of at most r edge decisions extends to the
   target. The signed target coefficient is irreducible.
2. At one nonzero rational assignment the coefficient has order
   τ=Ω(N) on N vertices. Even changing any fewer than τ edge
   values arbitrarily keeps it zero. All simultaneous endpoint,
   root separation and small-input rank guarantees of jetorder
   hold, with edit budget r.
3. At the same point **one global direction** recovers the exact
   order τ. Number the edges from zero in any order and send

       x_e → x_e (1 + u 3^index(e)).

   The point can be chosen to work for every numbering simultaneously.
   Section 4 gives a stronger algorithm with a short list of lines
   for all points satisfying specified local conditions. The list
   needs neither the board partition nor the cancellation groups.

These are examples and a sufficient test. Existence of good
directions at the constructed points does not justify a general
identity test.

## 1. Construction

Use m≥2 and the following integers:

    s=4r+6,   Q=2(r+1),   B=4Q,   L=B(m+s)+1,
    M=2Qm,    K=QL+M,    τ=M−Q(m+1)=Q(m−1).

Take B disjoint copies of the cyclic assignment board in
[jetorder §1](jetorder.md#1-a-cyclic-assignment-graph), without
any ladders and with the new L. Each board has m ordinary labels
followed by s reserve labels, and a left and a right hub per
label. Its options are

* jumps clockwise by 1 through s positions, at cost one,
* at each ordinary diagonal 2r+2 pairs of light and medium
  paths, of selected costs zero and one and idle cost zero,
* at each reserve diagonal a path of selected cost zero and
  idle cost L.

Connect all boards by a blue edge pq with blue arms p to right
hub 0 and left hub 0 to q in each board. Either pq is used, or
both arms at one board, by balance. In the latter mode treat the
removed row and column as a fixed artificial light choice at 0.
All edges are supported: with pq every board is free, and using
the arms replaces a light diagonal. Split all vertices into blue
port paths as in [jetorder §3](jetorder.md#3-splitting-and-the-coordinates-used-below),
including p,q. The arm at a board goes before the first pair.
This gives the structural properties and N=O(B(ms+s²+rm+sL)),
linear in m for fixed r.

An active reserve is one whose path is idle. The count is L times
the number of active reserves plus the number of jumps and selected
medium paths. The latter sum is below L, so exactly Q reserves
are active at K. A board with no active reserve has no jumps,
since among the ordinary labels jumps are strictly forward.

## 2. Local extension

Fix an ordinary witness to the decisions and retain its hub mode.
Each decision outside the hub costs at most one locked assignment
option: keep the chosen incidence at a port path, or the choice
at one end of a link to preserve the state of that link. This
also handles a forbidden edge. At p,q and on arms the mode itself
suffices. Include the artificial light choice if used. There are
at most r+1 locks in total.

On a board with h≥1 locked choices there is a completion using at
most 2h active reserves. Let ρ≤2h be the number of reserve labels
incident with locks. If h+1>s retain the old witness. Otherwise
keep max(0,h+1−ρ) additional untouched reserve labels available
and select the diagonals of all other untouched reserves.
Together with the locks this removes at most

    h+s−max(ρ,h+1) ≤ s−1

rows and as many columns. The remaining board has a jump-only
perfect matching by cyclic expansion: the original neighbors of
any nonempty row set S number at least min(m+s,|S|+s−1).
At most max(ρ,h+1)≤2h reserves can now be active.

Thus locked boards consume at most Q active reserves. Fill the
missing number using one fresh board per unit. On each use the
jump cycle through 0,1,...,m−1,m and back to 0 (last offset s).
Other reserves use their diagonals. On these and the locked
boards the total low count is at most

    (r+1+Q)m+Q ≤ M.

There are at least B−(r+1)−Q≥2Q free boards left. Use only
diagonals there, selecting the appropriate number of medium
options to reach M. Hence every list extends. Irreducibility
follows by the vertex grading argument of livefiber.

## 3. The order and the simultaneous tests

Normalize the path gains as in jetorder, including the bipartite
port cofactor signs. At each ordinary label i (including its
board index), let A_i,B_i be the sums of the light and medium
gains. Impose just B_i=0 at every label. Retain generic nonzero
scalars, in particular A_i≠0. The B_i use disjoint groups of
physical edge variables: their local path scalars and the port
scalings at their two hubs.

The endpoint proof of [jetorder §4](jetorder.md#4-endpoints-after-arbitrary-damage)
applies board by board under any r deletions. To spell out the
only change, freeze all choices at the extra hub intervals first.
Even split into many intervals, p,q have at most **one arm per
shore per board**. In one board there are at most r missing good
hubs on either side and 2r nongood intervals on either side.
Freeze also the latter choices. At most 3r+1 good labels per side
are now missing. The remaining jump matching exists by the same
clean-row expansion, with s=4r+6 and at most r damaged jumps.
It attains the maximum for these free rows. A full medium group
still has a cheaper light option at the minimum. Thus the signed
endpoint argument applies with the same relations.

For two residual factors each ordinary label still has a light
and medium pair untouched by both damage sets. The common
triangular substitution of [jetorder §5](jetorder.md#5-distinct-roots-across-the-entire-list)
works without change. At p,q use the same prefix reconstruction
of interval groups as at any hub. Thus simplicity, separation,
nonvanishing at one and the rank consequences of jetorder §6
hold on a nonempty open subset of the relation space.

At most Q boards can have jumps. Their total number of jumps is
at most Qm+Q. Group terms of the target determinant by the hub
mode and jump choices. Each remaining ordinary diagonal contributes
A_i or B_i. Every group has at least τ medium selections. This
also proves the assertion about fewer than τ changes by disjointness
and polynomial continuation to zero values.

The bound is attained using pq and Q fresh one-reserve cycles
as in Section 2. At order τ, formal monomials using these jump
variables and the pq choice cannot be contributed by different
jump sets or hub modes. For these choices the degree-τ part is
up to units

    [z^τ] ∏ (A_i + z B_i)

over the remaining ordinary diagonals. It is nonzero in the
independent transverse coordinates B_i. Thus the order is τ.
After p'≤r compatible decisions the restricted polynomial is
still nonzero formally, but its order at this point is at least
τ−p': requiring an edge acts by x_e ∂_e and forbidding it by
1−x_e ∂_e on a multilinear polynomial.

## 4. Restoring the coefficient

For the single direction in the result, differentiate a medium
sum after normalizing the port scalars. Each relative logarithmic
slope between two alternatives is a signed sum of distinct powers
of three along their alternating difference. It is nonzero by
the highest digit. Thus B'_i(0) is a nonzero linear form in the
medium gains modulo B_i=0. This is a **generic** assertion. The
forms for distinct labels use independent variables. At order τ
only the medium sums are differentiated, once each. Choose the
same jump monomial and pq as above. Different sets of medium
labels give different multidegrees in the remaining independent
medium gains. Their sum is nonzero. This adds just one open test
per numbering to the finite tests of Section 3. It does not say
all nongeneric scalar choices work.

Here is an alternative **uniform over all nonzero centers with
B_i=0 and A_i≠0**, without requiring the extra open tests.
Try all lists of Q+1 required physical edges, and evaluate the
restricted coefficient on

    x_e → x_e (1 + u v^index(e)).

A successful list exists: require pq and on Q boards the jump
from m−1 to m, using the corresponding external port edges.
All Q reserves are then committed. At the minimum possible order
τ all ordinary labels of those boards must jump. Such a permutation
is unique on each: every cycle must meet the sole available
reserve, and the ordinary labels along the rest of the cycle
are strictly increasing. All other boards are diagonal.

For each remaining label the derivative B'_i(0) in u is now
a nonzero polynomial in v. A private edge of any one medium
path has a nonzero derivative coefficient. More explicitly,
after removing a common monomial, the logarithmic slopes of the
path gains involve only edges local to the label. The common
factor's derivative is multiplied by B_i=0. These sets of indices
are disjoint, so the nonzero polynomials have distinct highest
degrees. In the degree-τ coefficient of u, the top v degree
therefore comes from exactly the τ largest degrees, multiplied
by nonzero light sums at all other labels. It survives without
any genericity condition on the center.

For E edges both parameters can be interpolated on integer grids
of size N E+1 by multilinearity of the original Pfaffian. Each
test uses ordinary signed coefficient evaluation after forcing
the guessed edges. A hit recovers a witness by vertex expansion.
Bit lengths are polynomial for polynomial-bit rational centers.
For fixed r this is a polynomial-size list. This guarantee concerns
the indicated centers on this family. It does not supply such a
center for an arbitrary unknown target.

[liveorder.py](liveorder.py) checks the local completion rule and
signed low-order formulas on compressed boards. The tests are
finite. No proof-assistant verification or general deterministic
algorithm for Exact Matching is claimed.
