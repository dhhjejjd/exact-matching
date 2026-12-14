# Support and cancellation in Du v3

This note checks the [withdrawn preprint](https://arxiv.org/abs/2604.01571v4)
at [version 3, Section 7](https://arxiv.org/html/2604.01571v3#S7.SS2).
The doubled example was supplied by the repository owner. We distinguish
three statements. Nothing here identifies the reason for withdrawal
or rules out a polynomial algorithm for Exact Matching.

## Doubled rows

In the notation of Definition 7.4 take row states (0,0), (0,1),
(1,0), (1,1) in that order and graph columns 0,1,2,3. With z = 位
and b = 位+1 the masked submatrix is

    1   z    0    0
    0   0   z虏   z鲁
    0   b    0   b鲁
    1   0   b虏    0

Each underlying row uses exactly one layer in each column. This is
a legal state submatrix, for example by taking these two underlying
rows in a four-row graph and setting their colors accordingly. The
column-to-row permutations are (0,2,3,1) and (3,0,1,2). They give
+z鲁b鲁 and -z鲁b鲁. The support is an eight-cycle with perfect matchings,
yet the determinant vanishes. The leading three-by-three minor is
-z虏b, so both the full matrix and its first three columns have rank
three over Q(位). Every three rows of the full matrix are independent.

Thus disjoint supports within each equal-base pair do not justify the
transfer following Definition 7.4. In particular the inference in the
proof of Proposition 7.6 from Hall coverage to full rank needs more
than this mask property. We have not realized all its graph, cofactor
and active-column hypotheses simultaneously.

This is the smallest possible square example with monic bases 位+i,
distinct nonnegative integer exponents and disjoint supports for
repeated bases. A support matching allows expansion past a singleton
row or column. Through order three, after such reductions, repeated
bases cannot occur since two disjoint rows of degree at least two
would require four columns. At order two the full mask is nonsingular
for distinct bases and exponents. At order three, with all degrees at
least two, the missing cells form a partial matching. With two or
three missing cells the determinant of the binary mask is nonzero,
so the leading coefficient is nonzero. With no missing cells the full
alternant has degree S-3, where S is the exponent sum. Indeed expand
each column by the binomial formula. Repeated powers of the row shifts
give proportional columns. The first surviving powers 0,1,2 give the
product of the Vandermonde determinants on shifts and on exponents
divided by two. With one missing cell the term removed has degree
S-1 by the same two-row calculation, so cancellation is impossible.

## The literal hypothesis in Proposition 7.1

[Proposition 7.1](https://arxiv.org/html/2604.01571v3#S7.SS1)
asks for pairwise coprime linear forms over Q. The doubled example
does not satisfy that hypothesis. For the statement as printed, put
a = 位, b = 位+2 and c = 2位+2. These forms have three different roots.
The matrix

    1   a   a虏
    1   b   b虏
    0   c   c虏

has a supported diagonal and determinant (b-a)c(c-a-b) = 0.
Here c is nonmonic. This example does not settle the variant with
pairwise distinct monic bases.

Even in the distinct monic case the proof's valuation step (a) fails.
Use the full mask with bases 位+1, 位, 位+2 and exponents 0,1,3.
Deleting the first row and first column gives a determinant equal
to 4位(位+1)(位+2), divisible by 位+1 although neither individual
product is. The full determinant in this example is nonzero.

## Check against reciprocal labels

Use the same eight-cycle **as a support graph**, with all edges blue
and target zero. Number the four state vertices 0 through 3 and the
columns 4 through 7. This is a separate Exact Matching input.
There is one sign-changing direction with s=8, so B=4 in the
[reciprocal argument](reciprocal.md). With p=13, parameter 8 gives
the two integer exponents 207 and 150. Parameter 11 gives 125 and
138, equal modulo 13 but different over the integers.

The proof there avoids modular ties on sign-changing primitive
exchanges to obtain a sufficient condition. Two minimum feasible
terms differ by independently feasible primitive exchanges. Their
cost changes are nonnegative and sum to zero, so a sign reversal
would require a tied sign-changing primitive exchange. In the
successful trial the minimum terms therefore share one sign and add
in characteristic zero. The proof does not infer a nonzero coefficient
from the support alone. This check does not eliminate the dependence
on the bound B.

Run `python check_du.py` with SymPy installed. The script enumerates
the two signed terms, tests Hall inequalities, verifies symbolic ranks
and determinants, and compares the reciprocal trials. No Lean
formalization or priority claim is made.

