"""Positive Pfaffian coefficient tests with optimal three-pair Walsh blocks.
Python 3.10+, standard library. Keep signhit.py in the same directory.
"""
from collections import Counter
from itertools import combinations, product
from math import prod
from random import Random

from signhit import bit, certificate, pfaffian


def amplitude(w):
    """Unsigned amplitudes on one or three pairs, and the restricted h=4 example."""
    if len(w) == 1:
        return int(w[0] != 3)
    if len(w) == 4:
        if not any(w):
            return 6
        if 0 in w:
            return 0
        pattern = tuple(sorted(Counter(w).values(), reverse=True))
        return {(3, 1): 5, (2, 2): 7, (2, 1, 1): 6}.get(pattern, 0)
    assert len(w) == 3
    if not any(w):
        return 3
    if 0 in w:
        return 0
    if w.count(3) >= 2:
        return 4
    if w.count(3) == 1:
        return 3 if len(set(w)) == 3 else 2
    return 3 if len(set(w)) > 1 else 0


def sign(w):
    return (-1)**w.count(3)


def terms(h):
    return [(w, sign(w)*amplitude(w)) for w in product(range(4), repeat=h)
            if amplitude(w)]


def split(seq):
    end = len(seq)//3*3
    for i in range(0, end, 3):
        yield seq[i:i+3]
    for x in seq[end:]:
        yield (x,)


def characters(pairs, linear):
    blocks = []
    for block in split(pairs):
        choices = []
        for w, weight in terms(len(block)):
            mask = 0
            for d, (a, b) in zip(w, block):
                mask ^= (0, a, b, a ^ b)[d]
            choices.append((mask, weight))
        blocks.append(choices)
    for selection in product(*blocks):
        mask, weight = linear, 1
        for v, c in selection:
            mask ^= v
            weight *= c
        yield mask, weight


def score(n, edges, k):
    """Zero iff no perfect matching has k red edges. Same input as signhit."""
    if n % 2 or not 0 <= k <= n//2:
        return 0
    options = [certificate(n, edges, k, t) for t in (0, 1)]
    if options[0] is None:
        return 0
    const, linear, pairs = min(options, key=lambda opt: len(opt[2]))
    base = 1 << (len(edges)+2)
    ans = 0
    for mask, weight in characters(pairs, linear):
        A = [[0]*n for _ in range(n)]
        for i, (u, v, red) in enumerate(edges):
            u, v = sorted((u, v))
            A[u][v] += (-1 if mask >> i & 1 else 1)*base**red
        value = pfaffian(A)
        # Extract the balanced digit before applying the possibly large weight.
        for _ in range(k+1):
            digit = (value+base//2) % base - base//2
            value = (value-digit)//base
        ans += weight*digit
    ans *= (-1)**const
    assert ans >= 0
    return ans


def margins(h):
    coeffs = terms(h)
    assert len(coeffs) == {1: 3, 3: 26, 4: 79}[h]
    if h == 3:
        assert sum(abs(c) for _, c in coeffs) == 79
    result = {}
    for x in product(range(4), repeat=h):
        val = sign(x)*sum(c*(-1)**sum(bit(a & b) for a, b in zip(w, x))
                          for w, c in coeffs)
        tx = tuple(3 ^ ((a >> 1) | ((a & 1) << 1)) for a in x)
        assert val == sum(abs(c)*(-1)**sum(a == b for a, b in zip(w, tx))
                          for w, c in coeffs)
        assert val > 0
        result[x] = val
    print(h, "pairs,", len(coeffs), "terms, margins", sorted(Counter(result.values()).items()))
    return result


def check_lines():
    centers = ("0110", "0021", "1002", "2200")
    lines = ("*021 *022 *110 *111 *112 *121 *210 *221 "
             "0*11 2*02 10*1 10*2 11*2 12*2 21*0 012*").split()
    assert len(lines) == 16 and all(len(w) == 4 and w.count("*") == 1 for w in lines)
    for x in product("012", repeat=4):
        cap = sum(all(a != b for a, b in zip(x, w)) for w in centers)
        use = sum(all(a == b or b == "*" for a, b in zip(x, l)) for l in lines)
        assert use <= cap


def check_graphs(tables):
    rng = Random(913)
    counts = Counter()
    examples = [(0, []), (4, [(0, 1, 1), (2, 3, 0), (0, 2, 1), (1, 3, 0)]),
                (6, [(a, b, 0) for a, b in combinations(range(6), 2)])]
    examples.append((12, [(a+d, b+d, int(a == 0))
                          for d in (0, 6) for a in range(3) for b in range(a+1, 6)]))
    for n in (4, 6, 8):
        for _ in range(30):
            edges = [(b, a, rng.randrange(2)) for a, b in combinations(range(n), 2)
                     if rng.random() < .48]
            examples.append((n, edges))
    for n, edges in examples:
        def visit(V, F, red):
            if not V:
                yield F, red
                return
            u = min(V)
            for i, (a, b, z) in enumerate(edges):
                if u in (a, b) and a in V and b in V:
                    yield from visit(V-{a, b}, F | (1 << i), red+z)
        matchings = list(visit(set(range(n)), 0, 0))
        for k in range(n//2+1):
            C = [certificate(n, edges, k, t) for t in (0, 1)]
            targets = [F for F, r in matchings if r == k]
            want = 0
            if C[0] is not None:
                _, _, pairs = min(C, key=lambda opt: len(opt[2]))
                for F in targets:
                    x = tuple(bit(a & F) + 2*bit(b & F) for a, b in pairs)
                    want += prod(tables[len(u)][u] for u in split(x))
                counts[len(pairs)] += 1
            else:
                counts[None] += 1
            have = score(n, edges, k)
            assert have == want and bool(have) == bool(targets)
    assert max(h for h in counts if h is not None) >= 6
    print(sum(counts.values()), "exact score checks, by h (None = inconsistent)", dict(counts))


if __name__ == "__main__":
    check_lines()
    check_graphs({h: margins(h) for h in (1, 3, 4)})
