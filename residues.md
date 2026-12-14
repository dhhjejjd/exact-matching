# What a fixed denominator degree detects

We give an exact residual matching test for the probes in
[poles.md](poles.md) and a graph where all the linear probes there
miss. The graph uses the default consecutive edge labels, default
prime and positive upper-triangular signs. A second example gives
formal cancellation in characteristic zero with algebraic labels.
For the broader rational function evaluation framework see
[Hu, van Melkebeek and Morgan](https://arxiv.org/abs/2211.01062).
We use only elementary interpolation for the matching specialization.

## A criterion by contracting prescribed edges

Take a simple graph on 2r vertices with m edges, distinct field
elements a_e, and signed edge scalars c_e different from zero.
Let P be the degree-k red coefficient of the Pfaffian with formal
edge variables X_e, including c_e in the matrix. Assume 1 <= D <= r.
Substitute X_e = 1/f(a_e) for a generic monic polynomial of degree D.

**Criterion.** The resulting rational function is nonzero exactly
when some D-edge matching S passes this test:

* Remove all its endpoints and subtract its red count from k.
* On every remaining edge e use the scalar

      c_e / product_{s in S} (a_e - a_s).

* Test the signed Pfaffian coefficient at the adjusted red count
  in the inherited vertex order. It must be nonzero.

If the finite field has more than 2m elements this is also equivalent
to a hit among the legal numerical probes. Thus one can test a degree
by looking at at most binom(m,D) residual instances, without a
generic coefficient grid. A hit recovers a witness by forcing
nonzero summands on the residual instance and adjoining S.

**Proof.** Write f(z) as the product of z-t_i over D independent
root variables. This substitution is injective on coefficient
polynomials by algebraic independence of the elementary symmetric
functions. Clear all denominators once. The resulting polynomial is

    H(t) = sum_M sign(M) product_{e in M} c_e
                       product_{e outside M} product_i (a_e-t_i),

summed over target matchings. It has individual degrees at most
m-r. Evaluate at D distinct assigned labels, corresponding to S.
Only matchings containing S survive. For a matching S this gives
the stated residual coefficient times a nonzero common factor:
the fixed edges contribute fixed signs after moving their endpoints
to the front, and one factors out all (a_e-a_s) for e outside S
and s in S. Nonmatching S give zero.

These distinct tuples suffice. Fix D-1 distinct labels and vary
the last coordinate among the remaining m-D+1 > m-r points. If
all values vanish, so does the polynomial in that coordinate.
Now free the other coordinates successively by the same argument,
with only the still-fixed labels excluded. This proves necessity
as well as sufficiency. Finally multiply H by the product of all
denominators to exclude illegal root choices. The individual
degrees are now at most 2m-r. Over a field larger than 2m some
legal tuple survives if H is nonzero. In particular split monic
polynomials suffice, allowing repeated roots.

## A complete miss at degree one

Use six disjoint squares on consecutive vertex blocks of four,
with local numbering 0,1,2,3. Off means 01 and 23. On means
03 and 12 except on the fourth square, where it means 02 and 13.
Only in the first four squares mark the first on edge red. At
target two there are binom(4,2) times four = 24 perfect matchings.
The crossing on the fourth block reverses its Pfaffian sign.

There are 24 edges and the prime from poles.py is 53. For each
of the first four blocks assign its off edges the two labels
(23 plus or minus a)/2, and its on edges (23 plus or minus b)/2,
using these rows:

    a     b
    3    15
    5     9
    7    13
   21    17

The labels are distinct integers in [0,23]. Use the remaining
eight labels on the last two blocks. For f(z)=z+t put
x=(2t+23)^2. After taking out the common off weights, the unsigned
on/off ratios are R_i=(x-a_i^2)/(x-b_i^2). The signed expression is

    R_1 R_2 + R_1 R_3 + R_2 R_3 - R_4 (R_1 + R_2 + R_3).

Clearing the four denominators gives

    848 x^3 - 338352 x^2 + 36032368 x - 766413072.

All coefficients vanish modulo 53. Independent all-blue blocks
multiply this zero. Thus every one of the 29 legal linear probes
fails. The same labeling works at degree one modulo 59, meaning
that a nonzero coefficient is then found. The example does not
refute testing several primes.

Degree two suffices over F_53. Pin one on edge in each of two
different red-bearing squares. This forces the other two squares
off, and the remaining blue blocks have nonzero formal matching
polynomials. For the numerical residual test, [residues.py](residues.py)
checks all two-edge choices with the displayed labeling and finds
224 nonzero tests. It also recovers and checks a witness by the
original monic quadratic probes.

## A related identity over algebraic labels

Use just the first four squares. Assign opposite labels plus and
minus sqrt(A_i) on the off side and plus and minus sqrt(B_i)
on the on side, with rows

    A     B
    109   73
    235    1
     25   67
    165   89

All sixteen labels are distinct. With x=t^2 the same signed
expression has ratios (x-A_i)/(x-B_i). On clearing denominators
the numerator is identically zero over the integers, as can be
checked by multiplying four linear factors per term. The graph
has six target matchings. Here any two pins on different on sides
force a unique target completion, so degree two succeeds by the
criterion. This example uses algebraic, not consecutive integer,
abscissas. It also works in any odd characteristic where all eight
numbers are distinct nonzero squares.

The checks use [poles.py](poles.py) alongside residues.py and
include both integer numerator expansions. They are finite checks,
not a formalization. Neither example rules out a universal higher
constant degree or a graph-dependent choice of points.
