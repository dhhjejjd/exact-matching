# A Fourier interval from overlapping alternating cycles

Fix a perfect matching A of a red-blue graph on 2n vertices.
A flip is an A-alternating cycle of positive gain, measured in
additional red edges. Two flips conflict if they share a vertex,
equivalently an A-edge. We are given two lists:

* Disjoint backup flips of total gain W.
* Candidate flips indexed by i, with gains g_i. These may overlap
  each other and the backups, including being identical to a backup.

Assume all listed gains are at most H, with 1 <= H <= n. No bound
on other cycles is needed. For example, backups can come from the
difference of a minimum and maximum matching, retaining only
positive gains up to H. The conclusion below only needs A and
the stated lists.

Write N[i] for the **closed** conflict neighborhood among candidates.
Let D_i be the sum of backup gains touched by i. Charge

    c_i = max(g_i/2, D_i - g_i/2).

Put L=n+1. For 1 <= j < L write t_j=min(j,L-j)/L and retain the
frequencies J with t_j >= 1/(2H). With ||x|| denoting distance
to an integer define

    s_ij = 4 ||t_j g_i||^2.

**Theorem.** Suppose nonnegative rational y_i satisfy

    sum over i in N[v] of y_i <= 1     for every v.

For a rational b > 0, test

    (sum_i y_i c_i)/b + sum_{j in J} product_i (1-y_i s_ij/3) < 1.   (1)

If it passes, every integer gain in [b,W-b] is attainable.
A deterministic polynomial-time algorithm in the graph and listed
input sizes finds a single disjoint pool of flips and recovers a
witness for each such gain by subset sums.

The key point is simultaneous choice. The candidates contributing
to different frequencies need not initially be compatible. The
proof only multiplies actual flip characteristic functions **after**
constructing an independent subfamily.

### An LP certificate

One can find sufficient y by ordinary rational linear programming.
In addition to the neighborhood constraints impose

    sum_i y_i c_i <= b/2,
    sum_i y_i s_ij >= 3 ceil(log_2(4L))    for j in J.

Then each product is at most exp(-sum_i y_i s_ij/3) <= 1/(4L).
The LP is sufficient only. The direct product test can succeed
under weaker assumptions. For a fixed length bound all candidate
cycles up to that length can be listed in polynomial time.

## Deterministic selection

Set m=max(1,ceil(sum_i y_i)), C=sum_i y_i c_i. Use m rounds,
with selected set R, available set U and r rounds left. Initially
R is empty and U contains all candidates. Maintain the potential

    (sum_{i in R} c_i + r C/m)/b
      + sum_{j in J} product_{i in R}(1-s_ij)
                     product_{i in U}(1-r y_i s_ij/(3m)).

Its initial value is (1)'s left side. Consider selecting each
v in U with probability y_v/m, doing nothing with the remaining
probability. Selecting v removes N[v] from U and adds v to R.
Decrement r in either case. The first term does not increase
in expectation since the expected new charge is at most C/m.

Fix a frequency, write s_i=s_ij and Z=sum_{i in U} y_i s_i.
Decrementing r alone multiplies the available product by at most
exp(Z/(2m)): each old factor is at least 2/3 and increases by
y_i s_i/(3m). At the new time, removing the neighbors of v
divides by a product at least 1-z_v/3, where

    z_v = sum_{i in N[v] intersect U} y_i s_i <= 1.

The reciprocal is at most 1+z_v/2. Including the new selected
factor gives a multiplier at most 1-s_v+z_v/2. By undirected
conflict symmetry and the neighborhood constraints,

    sum_{v in U} y_v z_v <= Z.

Hence the expected second multiplier is at most 1-Z/(2m).
The combined bound is at most one. A zero selected product stays
zero throughout. Choose a minimum-potential next state among the
moves and the skip. Rational comparisons suffice, with polynomial
bit lengths because each term has only polynomially many factors.
Thus the final disjoint R satisfies

    sum_{i in R} c_i < b,
    sum_{j in J} product_{i in R}(1-s_ij) < 1.                 (2)

## From smoothing to an interval

Put T=sum_{i in R} g_i. Independently include each selected flip
with probability one half. This is a new distribution on disjoint
flips. As in the [independent Fourier test](width.md), Fourier
inversion modulo L gives L times the probability of a requested
sum k. There is no wraparound for k in [0,n] because T <= n.
The zero frequency contributes one. After reflection, each other
frequency contributes in real part

    cos(2 pi (T/2-k)t_j) product_{i in R} cos(pi g_i t_j).

For |k-T/2| <= H/2 the frequencies below 1/(2H) are nonnegative.
The others have total absolute contribution less than one by (2)
and |cos(pi x)| <= 1-4||x||^2. For the latter use the chord bound
sin(pi u/2) >= sqrt(2) u on [0,1/2].

Consequently all integers in [0,T] within H/2 of T/2 occur.
In fact T >= H-1: otherwise k=T+1 would be within that window,
at most n, and impossible. The clipped interval therefore has at
least H consecutive integers, including the case T=H-1.

Discard every touched backup. Let D be the total discarded gain.
The others are disjoint from R and one another. Each gain at most
H extends the interval by that gain, since the shifted and original
integer intervals touch or overlap. With

    l = max(0,ceil((T-H)/2)),  u = min(T,floor((T+H)/2)),

we obtain [l,u+W-D]. Now l <= T/2, u >= T/2 and

    T/2 <= sum_{i in R} c_i,    D - T/2 <= sum_{i in R} c_i.

This contains every integer claimed in the theorem. After this
step even unused disjoint flips larger than H can be appended
whenever their gain is at most the current number of consecutive
integers and their supports avoid the pool.

## Example with competing gains

Use t independent bipartite assignment modules of four labels.
In each, take blue identities as A and add red arcs for a swap on
labels 0,1 and a directed triangle on 0,2,3. Both flips use label
0. Take all triangles as backups and both options as candidates.
Here W=3t, H=3, L=4t+1. Neither gain class alone can give a long
interval. The charges for a swap and a triangle are 2 and 3/2.

On [1/6,2/5) the swap score is at least 4/25. On [2/5,1/2]
the triangle score is at least 4/25. Put a=ceil((75/4) ln(4L)),
y_i=a/t and b=7a. When 2a<=t the neighborhood constraints hold
and each frequency product is at most exp(-4a/75)<=1/(4L).
The cost term is 1/2. Thus only logarithmic margins are needed
in this example. Its direct subset structure is elementary. The
point is to exercise the certificate.

Run [smooth.py](smooth.py) with Python 3.10+ and no dependencies.
The code accepts flip gains and sets of A-edge IDs, assuming the
flips are valid. It can group frequencies, using their minimum
score per candidate within a group and multiplying the term by
the group size, a conservative test. For t=1024 it uses a=192,
selects 70 swaps and 67 triangles, and checks witnesses for every
integer from 169 through 2833 after adding untouched backups.
It implements the rational rounding, not the optional LP search.
The argument is a hand proof. No certificate is guaranteed for
an arbitrary graph or target, so general Exact Matching remains open.

