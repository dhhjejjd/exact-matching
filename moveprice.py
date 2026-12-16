"""Bounded-gap isolation. Python 3.10+, standard library. See moveprice.md."""
from itertools import combinations, product
from math import comb, isqrt
from random import Random


def digit(m, a, p):
    return [pow(a, i, p) for i in range(m)]


def prime_after(x):
    p = max(x+1, 3)
    while any(p % i == 0 for i in range(2, isqrt(p)+1)):
        p += 1
    return p


def digit_primes(m, b, s, D, L, blocks=False):
    """b bounds directed moves globally, s bounds pieces. m,D,L,s >= 1."""
    assert min(m, D, L, s) >= 1 and b >= 0
    C = min(b, 2*D*comb(2*D*L, L))
    h = sum(comb(C, j) for j in range(min(2*D, C)+1)) if blocks else 2**C
    return tuple(prime_after((m-1)*n) for n in (b+comb(b, 2), s*h*h, comb(s, 2)))


def weights(m, b, s, D, L=1, blocks=False):
    """Lazy universal list, no transitions or partition required."""
    yield from triples(m, *digit_primes(m, b, s, D, L, blocks))


def long_progression(A, length):
    """Does the set of subset sums contain length consecutive multiples of d?"""
    sums = {0}
    for x in A:
        sums |= {t+x for t in sums}
    for d in range(1, sum(A)//(length-1)+1):
        run = 0
        for a in range(0, sum(A)+1, d):
            run = run+1 if a in sums else 0
            if run == length:
                return True
    return False


def threshold(D):
    for j in range(1, D+2):
        if all(long_progression(A, 2*D+2) for A in combinations(range(1, D+1), j)):
            return j


def product_weights(m, b, s, D):
    """Subexponential product bound. Worst-case primes can be very large."""
    assert min(m, D, s) >= 1 and b >= 0
    p = prime_after(max(2*D, (m-1)*(b+2*comb(b, 2))))
    C = min(4*D**2, b)
    K = 2*threshold(D)-1
    g = 2*K
    short = sum(comb(C, j)*2**j for j in range(1, min(g, C)+1))
    q = prime_after((m-1)*s*short)
    types = sum(comb(2*D, i)*(2*D)**i for i in range(K))
    h = min(2**m, s*(D+1)*types)
    r = prime_after((m-1)*comb(h, 2))
    yield from triples(m, p, q, r)


def triples(m, p, q, r):
    for a in range(p):
        first = digit(m, a, p)
        for u in range(q):
            second = digit(m, u, q)
            both = [x*(1+m*(q-1))+y for x, y in zip(first, second)]
            for v in range(r):
                yield [x*(1+m*(r-1))+y for x, y in zip(both, digit(m, v, r))]


def subset_sums(items, limit):
    return {sum(c) for k in range(min(len(items), limit)+1) for c in combinations(items, k)}


def test_prices():
    # Binary product with one incidence coordinate per option bit in this test.
    # Red gaps here are arbitrary integers. The proof needs only additivity.
    rng = Random(602)
    checks = ties = 0
    for gaps in [(1, 2, 4, 3)] + [tuple(rng.randint(1, 3) for _ in range(9)) for _ in range(25)]:
        n, D = len(gaps), max(gaps)
        if n == 4:
            prices = digit(4, 2, 5)
        else:
            prices = rng.sample(range(1, 14), n)
        slices = {}
        for x in product((0, 1), repeat=n):
            k = sum(d*u for d, u in zip(gaps, x))
            w = sum(d*u for d, u in zip(prices, x))
            slices.setdefault(k, []).append((w, x))
        for rows in slices.values():
            checks += 1
            best, P = min(rows)
            winners = [x for w, x in rows if w == best]
            available = {}
            for i in range(n):
                delta = 1-2*P[i]
                available.setdefault(delta*gaps[i], []).append((delta*prices[i], i))
            moves = {i for group in available.values() for _, i in sorted(group)[:2*D]}
            assert len(moves) <= 4*D*D
            assert all(all(i in moves or P[i] == x[i] for i in range(n)) for x in winners)
            if len(winners) == 1:
                continue
            ties += 1
            # Verify the primitive-direction test on actual second-digit hashes.
            for a in range(1009):
                c = digit(n, a, 1009)
                vals = [(1-2*P[i])*c[i] for i in moves]
                t = min(2*D, len(vals))
                if len(subset_sums(vals, t)) == sum(comb(len(vals), j) for j in range(t+1)):
                    sums = [sum(d*u for d, u in zip(c, x)) for x in winners]
                    assert sums.count(min(sums)) == 1
                    break
            else:
                raise AssertionError("sparse hash failed")
    assert ties
    print(checks, "slices,", ties, "ties at first digit")


def test_tokens():
    # Verify all avoid sets on two-element tokens with a four-token budget.
    sets = [frozenset(pair) for pair in combinations(range(9), 2)]
    rng = Random(23)
    sizes = []
    for _ in range(50):
        rng.shuffle(sets)
        winners = {}
        for k in range(5):
            for Y in combinations(range(9), k):
                i = next(j for j, X in enumerate(sets) if X.isdisjoint(Y))
                winners[i] = Y
        assert all(not sets[i].isdisjoint(winners[j]) for i, j in combinations(sorted(winners), 2))
        assert len(winners) <= comb(6, 2)
        sizes.append(len(winners))
    print("candidate sizes", min(sizes), max(sizes))


def test_deviations():
    # Generate nondecreasing sequences of nonzero signed gaps. At each step
    # reject a new zero subset sum, independently of the length bound.
    for D in range(1, 9):
        alphabet = list(range(-D, 0))+list(range(1, D+1))
        t = threshold(D)
        def visit(seq, start, sums, total):
            count = 0
            if abs(total) <= D:
                assert len(seq) < 2*D
                assert len({x for x in seq if x > 0}) < t
                assert len({x for x in seq if x < 0}) < t
                count = 1
            # Test through length 2D. After a positive term no negative
            # gap can be appended in this ordering.
            if len(seq) == 2*D or total > D:
                return count
            for i in range(start, len(alphabet)):
                x = alphabet[i]
                if -x not in sums:
                    count += visit(seq+[x], i, sums | {s+x for s in sums}, total+x)
            return count
        n = visit([], 0, {0}, 0)
        print("gap bound", D, "threshold", t, "eligible multisets", n)


def test_transport():
    # Three ordinary blocks form a six-cycle of first-price ties.
    # The fourth block brackets target seven at lambda=1/8.
    A = [[(0, 0), (1, 6), (2, 9)], [(0, 0), (2, 7), (4, 15)],
         [(0, 0), (4, 21), (1, 10)], [(0, 0), (8, 1)]]
    moves = [(i, d-e, p-q) for i, B in enumerate(A)
             for (d, p), (e, q) in combinations(B, 2)]
    assert len(set(abs(x) for _, _, x in moves)) == len(moves)
    assert all(i == j or x*e != y*d for (i, d, x), (j, e, y) in combinations(moves, 2))
    assert all(8*p > d for B in A[:3] for d, p in B[1:])
    feasible = [z for z in product(*A) if sum(d for d, _ in z) == 7]
    assert len(feasible) == 2
    assert all(sum(p for _, p in z) == 34 for z in feasible)
    union = {(i, d) for z in feasible for i, (d, _) in enumerate(z) if d}
    assert len(union) == 6 and all(sum(b == d for i, b in union) == 2 for d in (1, 2, 4))
    # Encode each nonempty option as one bit, in order of increasing price.
    order = sorted(p for B in A for _, p in B[1:])
    costs = digit(len(order), 2, 137)
    totals = [sum(costs[order.index(p)] for _, p in z if p) for z in feasible]
    assert len(set(totals)) == 2
    print("transport cycle, first price 34, second prices", totals)


if __name__ == "__main__":
    test_prices()
    test_tokens()
    test_transport()
    assert long_progression(range(1, 9), 18)
    test_deviations()
    # First winners collide across pieces and within a piece at seed zero.
    F = [(0, 1), (2, 3), (1, 2)]
    for j, w in enumerate(product_weights(4, 2, 2, 1), 1):
        sums = [sum(w[i] for i in x) for x in F]
        if sums.count(min(sums)) == 1:
            break
    else:
        raise AssertionError("list exhausted")
    print("universal list first hit", j)
