# Odd rings force a width or a large cover

Consider deterministic Exact Matching reductions that replace whole
regions by ordinary matching gadgets. Can prices and shared private
vertices remove the five-cycle obstruction in
[gatestar, Section 6](gatestar.md#6-scope-and-a-five-cycle-obstruction)?
Here is a negative answer in a precise interface model, for **every
odd length q at least five**.

Write P_t for the nonnegative degree-one relaxation with the odd-set
inequalities

    x(E(U)) <= (|U|-1)/2       for odd |U| <= t.

For a cost vector, its width on P_t is its maximum minus minimum
on that polytope. We construct red-blue instances with integer and
P_q width k+1. For m rings a reduction to P_(q-2) width at most B
needs at least

                  binom(m,k)
    ---------------------------------------                       (1)
    sum_{j=0}^k binom(floor(2B),j) q^(k-j)

branches in the model below. In particular for q=5 this obstructs
a direct reduction to the [triangle-width algorithm](gatestar.md).
At fixed q,k,B the exponent k in m is sharp. Even B bounded by a
function of q,k times m^a with fixed a<1 does not allow a cover of
size f(q,k) poly(m) with polynomial degree independent of k.

The theorem is about covering terminal choices. **It does not give
a lower bound on deciding Exact Matching.** In fact the spectra of
the example graphs are easy. The main ingredients are a product
identity for unsigned configuration polynomials and a half-integral
vector forced by the cycle interface.

## 1. Instance and model

Take m disjoint q-cycles, q=2s+1, and 1<=k<m. Their vertices are
the terminals. There are L=m+2k+2 supply vertices. Join every
terminal to every supply vertex and form a clique on the supplies.
Replace every one of these exterior edges by a private path of
length q. Color the original ring edges red and everything else
blue.

An exterior path uses either both endpoints or neither in an
integral solution. Thus any requested set of exiting terminals of
size at most L and congruent to L modulo two can be served. Pair
the leftover supplies in the clique. Within a ring a legal exit
set leaves a perfect matching on its complement. It is odd, and
the residual matching is unique since removing a nonempty set
breaks the cycle into paths. Equivalently all cyclic gaps between
exits are odd.

For exit sets X_i the red total is

    sm - sum_i (|X_i|-1)/2.

It ranges from sm-k-1 to sm. The same extrema hold over P_q.
Indeed every ring contributes at most s, and total outward
demand is at most L by the degree equations along the paths.
The extrema are attained by choosing k+1 consecutive triples
on distinct rings, or only singletons. The target is sm-k.
Already the following subfamily must be covered:

* On k sites take the consecutive triple 012, using cyclic labels
  0 through q-1 on each site.
* On each other site choose an arbitrary singleton.

This gives binom(m,k) q^(m-k) distinct target profiles.

A branch keeps the exterior and its zero prices. It replaces all
rings by **one arbitrary finite loopless graph** on their terminals
and any private vertices, with integer edge prices. Parallel edges
are allowed. A configuration is a matching of this graph saturating
the private vertices. Its unmatched terminals are its exits.
We require the following.

1. Every configuration has legal ring exits at each site, even
   before checking exterior capacity and prices. The graph can
   discard profiles and need not be given in separated pieces.
2. A branch accepts by total price, using any fixed set of
   accepted values. Every accepted perfect matching must have a
   target profile of the original problem, i.e. red total sm-k.
   Prices away from acceptance need not equal original costs.
3. The branches together realize the specified target profiles
   by accepted perfect matchings. The P_(q-2) width of the entire
   priced graph in each useful branch is at most B.

These are substantive hypotheses. A reduction changing the
exterior, permitting illegal exits off target, using auxiliary
acceptance tests or preserving just one witness need not obey
(1). The integer scale matters too: multiplying all prices and
the guard by a tiny positive rational can trivially shrink width.

## 2. Why private sharing does not couple the sites

This part only needs fixed parity of the exit count per site.
Compare two configurations by symmetric difference. Every path
with endpoints has its two ends in the same site. Otherwise
flipping it in one configuration violates parity. Swapping the
two matchings along all paths of one site therefore exchanges
just that site's exit sets. In particular realized profiles form
a Cartesian product.

Give each physical edge its own commuting variable. For profile
X let F_X be the sum of configuration monomials, with coefficient
one. If Z,W arise from X,Y by interchanging one site, then

    F_X F_Y = F_Z F_W.                                           (2)

Swapping the corresponding paths is an involution on ordered pairs
preserving every edge multiplicity. These polynomials count genuine
matchings without signs. There is no claim about Pfaffian coefficients
after identifying edge variables.

We need independence of the **configuration choices**, not just
their profiles. Factor the nonzero F_X over the rationals, normalizing
irreducibles to leading coefficient one for a fixed monomial order.
Every multiplicity is zero or one by multiaffinity. By (2) it is a
sum of functions of individual sites plus a constant: its change
on altering one coordinate is independent of all the others.
A zero-one function of this form depends on at most one coordinate,
since the coordinate ranges add on a product. Assign each factor
to that coordinate, or to a common part if constant.

Variables of different owners are disjoint. Factors of different
owners can occur together, and degrees in a variable add under
multiplication. For a fixed profile we now have a product on
disjoint variables, one polynomial per owner. All combinations
of their monomials occur without cancellation, and each factor
group has coefficients one by using the leading terms of the
others. In particular live edges of different owners cannot meet
at a vertex: otherwise their monomials could be chosen together
in a configuration. Ignore edges in no configuration.

Thus one can fix the common part and choose the site parts
independently. Each terminal whose status varies belongs to
its own site. Any other occupied vertex of an owner is covered
in every choice for that owner. Always-unmatched terminals play
no role in its edge set. In particular in a site allowing all
singletons, the site part covers all its vertices except exactly
the designated exits. This is a structural proof, with no
factorization algorithm needed for the bound.

## 3. A full site realizes every ring matching

Call a site full if all q singleton exit sets and 012 occur.
Starting with a consecutive run of t exits, t odd and 3<=t<q,
compare 0,...,t-1 to the singleton t. The path from t must
end at 0, since replacing any other exit leaves an even gap.
Flipping rotates the run by one. Compare the run next to its
shift by two. The four changing terminals are 0,1,t,t+1.
The path from 0 cannot lead to t+1 since that would leave an
even gap at the end of the first run. It cannot lead to t
since the other run would then have a gap from 0 to 2.
So it leads to 1, and the swap yields a run of t+2 exits.
Induction gives the all-exit status.

For the rest of the proof index a local status by its **internal
ring matching** H. In particular the all-exit status is indexed
by the empty matching. Let P_H denote the site polynomial from
Section 2, with other owners fixed and divided out. Given H and
the empty matching, a switching path must join adjacent covered
terminals: switching just that path into the empty matching must
give a legal pair. These pairs partition the covered vertices,
whose cycle matching is unique, so the paths pair them exactly
as H does. In particular every one-edge status e occurs since
every edge belongs to some singleton-exit matching.

Conversely compare H minus e with the one-edge matching e.
The ends of e must be paired to each other. If a path exchanged
one end with another vertex, both new sets of covered vertices
would still be legal and partition the same vertices, giving a
different cycle matching on their union. This argument also
allows one to add any disjoint edge to a realized H when their
union is a cycle matching. Thus all statuses occur. The forward
and reverse switches are inverse bijections. As in (2),

    P_H P_empty = P_(H-e) P_e,
    P_H P_empty^(|H|-1) = product_{e in H} P_e     (H nonempty).   (3)

## 4. The half-integral closure and price rigidity

Use a common term order and denote the incidence vector of
the leading monomial of P_H by M_H. Let N_i be this vector
for the singleton exit i, and M_0 here denote the all-exit
vector M_empty. Leading monomials multiply in (3), so

    M_H = M_0 + sum_{e in H} (M_e - M_0).

Each ring edge occurs in s of the q singleton-exit matchings.
Consequently the vector

    y = M_0 + (1/2) sum_e (M_e - M_0)
      = (sum_i N_i - M_0)/(q-1)                                 (4)

is half-integral. It is nonnegative since its numerator is at
least -1 in each coordinate and q-1>=4. Every vertex of this
part has degree one in y, including the q terminals. For any
odd set U of fewer than q vertices,

    y(E(U)) <= q/(q-1) * (|U|-1)/2 < |U|/2.

Half-integrality gives the required odd inequality. Equivalently
the degree-two multiset 2y has no odd component shorter than q.
Indeed an odd component would itself violate the inequality.
This is a closed fractional state, with no terminal demand.

Suppose now that all singleton choices of this owner have the
same integer price c, including all monomials at each singleton.
We claim every local price is determined by |H|. To see this,
take the multiplicity of any irreducible factor in (3) instead
of a leading exponent. The same affine relation gives, writing
a_0 for its multiplicity at the empty status and a_e for its
one-edge multiplicities,

    sum of its singleton multiplicities = q(1-s) a_0 + s sum_e a_e.

If the left side is zero then s divides a_0 because gcd(q,s)=1.
Since s>=2 and a_0 is zero or one, a_0=0 and all a_e vanish.
Thus every irreducible occurring anywhere occurs at a singleton.

In a polynomial ring graded by the integer edge prices, a factor
of a homogeneous polynomial is homogeneous: the highest and
lowest weight parts multiply without vanishing, so the weight
ranges add. Negative prices cause no difficulty. Hence every
P_H is homogeneous. Its price is the price of M_0 plus a sum
of increments on its ring edges by (3). Comparing the near-perfect
ring matchings leaving i and i+2 free equates the increments on
the two consecutive edges between them. All increments have a
common integer value d. The price of y is therefore

    price(M_0) + q d/2 = c + d/2.                                (5)

The divisibility step uses q>=5. It explains why a triangle can
behave differently.

## 5. Width counts the full sites

Fix one accepted configuration of the indicated target subfamily.
For any full site with constant singleton price, d cannot be zero.
If it were, toggle just this site between a singleton and the
consecutive triple. The new internal configuration exists at the
same price. Its exterior demand changes by two in either direction
and can still be served. The unchanged price test would accept a
wrong total.

Each full site now supplies two possibilities differing in price
by at least 1/2. If singleton prices vary use two singletons,
whose prices differ by at least one. Otherwise use a singleton
and (4), invoking (5). Fix all other owners as in the accepted
configuration. Choose the cheaper alternatives simultaneously,
then the dearer ones simultaneously.

Both choices extend to P_(q-2) of the entire branch. The number
of exiting terminals is integral and no larger than the original
target demand m+2k. Link them to distinct supplies. If an even
number of supplies remain, pair them. If an odd number remain
there are at least three, so use a half triangle in the supply
clique and pair the rest. On each long path use alternating
values x,1-x starting with its assigned edge value x. The only
new odd half-cycle has length 3q. Along with (4), the resulting
doubled multiset is degree two with no short odd component.
This suffices for every odd inequality below order q: on an odd
set the number of crossing copies is even, and zero would require
an entire odd component inside that set.

The exterior has zero cost. The total difference is at least
r/2 for r full sites, proving r<=2B.

## 6. Counting and sharpness

Let u further sites allow 012 but lack at least one singleton.
The rest cannot be activated in our subfamily. If j of the k
triples are at full sites, put t=k-j. For t<=u at most

    binom(r,j) binom(u,t) q^(m-k) ((q-1)/q)^(u-t)

profiles can be covered, since every inactive site among these
u has at most q-1 singleton choices. Use

    binom(u,t) ((q-1)/q)^(u-t) <= q^t

by the binomial theorem. Summing and dividing the total number
of profiles by this upper bound proves (1). The denominator is
at most (k+1) (q+2B)^k. For fixed k and B growing as m^a
with a<1, the lower bound grows at least as m^((1-a)k) up
to a constant depending on k,q and the width prefactor.
Choosing k large proves the asserted obstruction to an FPT-size
list. The input order is polynomial in m for fixed q.

Conversely all target profiles, even beyond our subfamily,
can be covered with O_{q,k}(m^k) branches of width zero.
Prescribe at most k nonsingleton sites and their legal exits
with total excess k, where the excess of X is (|X|-1)/2.
At each prescribed site force every nonexit by a private leaf
and give the exits no internal neighbor. At an unprescribed
site use q-1 independent private vertices adjacent to every
terminal of that site. Exactly one terminal then exits.
Give all edges price zero and accept zero.

The examples have P_(q-2) width growing with m before reduction:
half on every ring closes it with no short odd component.
Complete the supplies as above. The resulting red total is
mq/2, whereas the integer maximum is sm. Thus the distinction
between two successive odd-set orders is real. Nothing here
excludes a method that computes totals directly or changes the
representation of the exterior.

## 7. Checks

Run `python ringcover.py` with Python 3.10 or later, no extra
packages. The checker enumerates cycle statuses at lengths
5, 7, 9 and 11, tests forced switches, and compares coefficients
of the unsigned product identities using explicit multisets of
physical edges. It includes parallel choices, subdivisions and
a coupled graph with a free alternating square and dead links.
It checks (4) in several term orders and tests the degree and
odd-component certificates on the long-path host. These are
finite checks of the arguments, with no proof-assistant claim.
The unrestricted deterministic polynomial-time question remains
open here.

