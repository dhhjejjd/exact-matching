# Mixed gains: carrying coefficients between real-rooted sections

This extends the [two-pole test](rolle.md) to unequal gains under
sign conditions. No decomposition needs to be supplied to the
algorithm. The argument is about nonvanishing under a fixed family
of substitutions. It is not a new way to solve subset sum when the
switches themselves are given.

Suppose that, after removing fixed edges, the target matchings are
exactly the choices of sides on independent alternating cycles whose
gains sum to K. Switch i has low and high sides with positive integer
difference d_i in red counts. Measure K from the all-low choice.
Use distinct real edge labels and arbitrary nonzero real edge scalars.

## One pair of poles for a divisibility chain

Let the distinct gains form a chain under divisibility. Divide the
gains and target by the smallest gain, rejecting nonintegral targets.
Write the normalized gains as 1 = g_1 | ... | g_h = D.

Choose a switch of gain D and incident edges e,f on its opposite
sides. Evaluate the other edges j at

    c_j / ((a_j-a_e)(a_j-a_f)).

For each nonpivot switch let u_i be its signed high-side product
divided by its signed low-side product at these weights. Use the
local Pfaffian signs after grouping cycle vertices.

**Claim.** Suppose some sign sigma in {1,-1} satisfies

    sigma^(d_i normalized) u_i > 0

for every switch strictly below D. The other switches of gain D
may have arbitrary ratios. If the target exists, at least one of
the two forced tests at e and f is nonzero. In particular quadratic
denominators suffice regardless of the number of levels. It is
enough for one pivot pair to meet the hypothesis. For instance,
if its labels are consecutive in sorted order, the denominators
do not change any other edge sign.

By the joint-pole argument in rolle.md the two tests, up to nonzero
constants, are coefficients at K and K-D in the product of
1+u_i z^(d_i normalized) over nonpivot switches. Substituting
sigma z preserves their zero status. Call the resulting polynomial F.

### Section fact

If P is a product of factors 1+a z with a positive, every nonempty
section taking coefficients in positions r,r+q,r+2q,..., 0 <= r < q,
is real-rooted with positive coefficients and negative roots. For
background on section interlacing see [Interlacing Polynomials and
the Veronese Construction](https://arxiv.org/abs/1806.08165).
Here is a direct argument for this special case.

For q=1 there is nothing to prove. Until degree q-1, the nonempty
sections are constants. At degree q-1 all are positive constants.
For t in the upper half-plane of argument phi, maintain nonzero
section values P_j(t) with lifted arguments satisfying

    theta_0 >= theta_1 >= ... >= theta_(q-1) >= theta_0 - phi.

Multiplication by 1+a z sends each P_j to P_j + a P_(j-1)
for j positive, and P_0 to P_0 + a t P_(q-1). The new arguments
lie respectively in [theta_j,theta_(j-1)] and
[theta_0,theta_(q-1)+phi]. Each interval has width less than pi.
Thus no sum vanishes and the ordering persists. Real coefficients
exclude lower half-plane roots by conjugation, proving the fact.

### Applying the fact

Start with the factors of gain one. Before including the next level
with ratio q = g_(j+1)/g_j, extract the section of the current
polynomial indexed by the current target modulo q. Divide the current
target by q, rounding down. This loses no relevant terms because
every later factor uses powers divisible by q in the current units.
In particular both queried indices use the same section at every step.
Then multiply by the new level's linear factors in the new units.

Until the final multiplication the sections are positive and
real-rooted by the fact above, hence factor into positive linear
factors up to a positive scalar. A feasible target excludes empty
sections: the lower-level part of any realizing choice supplies
the required residue. At the last level the remaining linear factors
may have either sign. The polynomial is still real-rooted with
nonzero constant and leading coefficient. For a single level start
directly with these last factors.

The two queries have become consecutive indices. At least one is
within the degree range by feasibility, since the pivot can supply
zero or one final unit. If only one is in range it is an endpoint.
Otherwise Rolle's theorem forbids simultaneous zeros, as in rolle.md.
This proves the claim.

## Beyond chains: a simultaneous carry

First divide all gains and the target by the gcd of all gains,
rejecting a nonintegral target. In these units let L be the least
common multiple of the gains and put q_d=L/d
for each distinct d. Assume the q_d are pairwise coprime. This
includes **any two distinct gains**. Choose q_b pivot switches of
one gain b and one incident pair on each. Require at least q_b+r_b
switches of that gain in total, where r_b is the least nonnegative
solution to b r_b = K modulo q_b (zero for modulus one). Use all 2q_b labels as roots, so every remaining edge j has
weight c_j divided by the product of a_j minus each root label.
Assume that within each remaining gain class the signed ratios all
have the same sign, possibly different between classes. A class
with q_d=1 needs no sign restriction.

**Claim.** If the target exists, degree 2q_b suffices. In particular
for gains a < b the degree is 2a/gcd(a,b) when there are enough
b switches and the sign condition holds. This is a constant only
when the indicated quotient stays bounded.

Use two forced patterns: all pivots low, or all high. The remaining
target indices are K and K-L. Both tests are necessary zeros if
the formal rational function vanishes: introduce one independent
root per chosen edge, multiply out the pole at the chosen side of
each pivot and specialize those roots first. Each specialization
forces that edge. Then specialize the partners' roots. No forced
term contains a partner, so these are regular substitutions.
The other factors of the forced switches are nonzero constants.

A class count n_d in any solution is fixed modulo q_d, because
all other gains are divisible by q_d and d is invertible modulo
q_d when q_d>1. Indeed any common prime would divide every gain.
Write r_d for its least residue, zero for modulus
one. Removing the pivots does not change these residues for either
test. The pivot capacity hypothesis leaves room for r_b.

For each class take the r_d section modulo q_d of the product of
its remaining linear factors. Each result has nonzero endpoints
and only real roots. For a negative class substitute minus the
variable before sectioning, then restore the sign by an overall
factor and possibly a variable negation. Multiply the sections.
At index (K-sum d r_d)/L and one less, the coefficients are the
two forced tests up to nonzero factors. Feasibility puts at least
one index in range: removing between zero and q_b selected pivots
can reduce the integer quotient in class b by at most one when
comparing its full and residual capacities. The same consecutive
coefficient argument proves nonvanishing.

If no class has q_b+r_b available switches, all feasible class
counts are fixed. In that case coherent signs within every class
at the original weights directly give a nonzero coefficient.

## Limits and checks

The sign condition matters for the one-pair conclusion. With gains
2 (pivot), 1,1,2 and remaining ratios 1,-1,1 the residual polynomial
is (1+z)(1-z)(1+z^2)=1-z^4. Target 3 exists but indices 3 and 1
both vanish. This defeats that pivot, not the entire quadratic list.

[carry.py](carry.py) compares section calculations against direct
products and checks actual signed graph tests using [rolle.py](rolle.py)
and [signhit.py](signhit.py). The forced tests use exact arithmetic.
The general polynomial list and witness argument for fixed degree is
as in rolle.md. These are finite checks without formal verification.
Arbitrary mixed signs below the top level and unrestricted overlapping
matching families remain outside the result.
