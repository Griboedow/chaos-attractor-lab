"""Integer transplantation identities for the marked covers.

A kernel key is (D11, D12, D22, w1, w2), acting by translation of (C,u).
The upper-left 2-by-2 block suffices in every dimension k >= 2. Composition
is convolution on the additive group of offsets, so one column checks all.
"""

from collections import Counter
from itertools import product


ZERO = (0, 0, 0, 0, 0)


def plus(a, b, p):
    return tuple((i + j) % p for i, j in zip(a, b, strict=True))


def opposite(a, p):
    return tuple(-i % p for i in a)


def nonzero(a):
    # Unary plus on Counter would incorrectly discard negative coefficients.
    return {t: c for t, c in a.items() if c}


def compose(a, b, p):
    result = Counter()
    for x, u in a.items():
        for y, v in b.items():
            result[plus(x, y, p)] += u * v
    return nonzero(result)


def orthogonal(p, delta):
    """Expand p^2 times the orthogonal map for any prime p."""
    orth = Counter()
    # The distinguished line is spanned by e1. Its projector together with
    # the constant projector is the average of all e1 translations.
    for x in range(p):
        key = (delta, 0, 0, x, 0)
        orth[key] += p
    # Each other line is spanned by (slope, 1).
    for slope in range(p):
        for x, y in product(range(p), repeat=2):
            key = (0, (delta * slope) % p, delta, x, y)
            j = (x - slope*y) % p
            orth[key] += p * (j == 0) - 1
    return nonzero(orth)


def build_odd(p, delta):
    """Expand the two maps of product p^3 for odd p."""
    assert p % 2 == 1
    forward, backward = Counter(), Counter()
    for x in range(p):
        key = (delta, 0, 0, x, 0)
        forward[key] += 1
        backward[opposite(key, p)] += p
    for slope in range(p):
        for x, y in product(range(p), repeat=2):
            key = (0, (delta * slope) % p, delta, x, y)
            j = (x - slope*y) % p
            forward[key] += (j == 0) - (j == 1)
            back = (0, (-delta * slope) % p, (-delta) % p, x, y)
            backward[back] += p - 1 - j - (p - 1)//2
    return nonzero(forward), nonzero(backward)


def build_binary(q):
    """Expand a binary pair of product 4q, allowing r = -q."""
    assert q > 0 and q % 8 in (3, 5)
    r = q if q % 8 == 5 else -q
    n = (r - 1) // 4
    forward, backward = Counter(), Counter()
    for x, y in product(range(2), repeat=2):
        for matrix, on_line in (((1, 0, 0), y == 0),
                                ((0, 0, 1), x == 0),
                                ((0, 1, 1), x == y)):
            key = (*matrix, x, y)
            forward[key] += on_line + (n - 1)//2
            backward[key] += r * on_line - (n + r)//2
        key = (1, 1, 0, x, y)
        forward[key] += (n + 1)//2
        backward[key] += (r - n)//2
    return nonzero(forward), {k: (r//q)*v for k, v in nonzero(backward).items()}


def check_kernel(kernel, p, trace):
    for (a, b, c, x, y), coeff in kernel.items():
        assert (a + c - trace) % p == 0
        # Shifts by Dv for the two basis vectors generate all of im D.
        for u, v in [(a, 0), (b, c)]:
            assert kernel[a, b, c, (x + u) % p, (y + v) % p] == coeff


def check(p, delta):
    orth = orthogonal(p, delta)
    check_kernel(orth, p, delta)
    transpose = {opposite(t, p): c for t, c in orth.items()}
    assert compose(orth, transpose, p) == {ZERO: p**4}
    assert sum(orth.values()) == p*p
    if p == 2:
        for q in (3, 5, 11, 13, 19, 29, 37):
            forward, backward = build_binary(q)
            check_kernel(forward, 2, 1)
            check_kernel(backward, 2, 1)
            assert compose(forward, backward, 2) == {ZERO: 4*q}
        return
    forward, backward = build_odd(p, delta)
    check_kernel(forward, p, delta)
    check_kernel(backward, p, -delta)
    assert compose(forward, backward, p) == {ZERO: p**3}
    assert [sum(a.values()) for a in (forward, backward)] == [p, p*p]


def inverse_parity(values):
    """Parity of the inverse Walsh transform, or None if nonintegral."""
    if len(values) == 4:
        a, b, c, d = values
        nums = a+b+c+d, a-b+c-d, a+b-c-d, a-b-c+d
    elif len(values) == 2:
        a, b = values
        nums = a+b, a-b
    else:
        nums = values
    n = len(values)
    if any(x % n for x in nums):
        return None
    return tuple((x//n) % 2 for x in nums)


def binary_possible(r, transpose):
    """Exhaust all Walsh spectra at k=2, p=2, d=4r, independently of the formula.

    At each trace-one offset the image has two cosets, with coefficients
    a,b. The trivial and the unique nontrivial surviving vector character
    give a+b and a-b after division by 2. Thus parity is the only gluing
    condition. The four offsets form an affine binary plane. Group them by
    image line into consecutive blocks of sizes 2,1,1. Each nontrivial
    vector character selects one block, itself an affine space. At each
    matrix character the two Walsh values have product r. In the transpose
    case they also coincide since the offsets are self-inverse.
    """
    divisors = [s*i for i in range(1, r+1) if r % i == 0
                and (not transpose or i*i == r) for s in (-1, 1)]

    def patterns(n):
        for left in product(divisors, repeat=n):
            a = inverse_parity(left)
            if a is None:
                continue
            b = inverse_parity(tuple(r//v for v in left))
            if b is not None:
                yield a, b

    one, two = set(patterns(1)), set(patterns(2))
    for a, b in patterns(4):
        if ((a[:2], b[:2]) in two and (a[2:3], b[2:3]) in one
                and (a[3:], b[3:]) in one):
            return True
    return False


def check_binary_classification(limit):
    for r in range(1, limit//4 + 1):
        # A divisor congruent to 3 or 5 mod 8 exists exactly when some
        # prime divisor has that property (1 and 7 are closed under products).
        expected = r % 4 == 0 or any(r % q == 0 and q % 8 in (3, 5)
                                    for q in range(3, r+1, 2))
        assert binary_possible(r, False) == expected, 4*r
        square = any(4*j*j == r for j in range(1, r+1))
        assert binary_possible(r, True) == square, 4*r


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    check(2, 1)
    check_binary_classification(128)
    print('p=2, explicit products and exhaustive k=2 classification through d=128')
    for prime in (3, 5, 7):
        for difference in range(1, prime):
            check(prime, difference)
        print(f'p={prime}, all {prime-1} differences, products {prime**3} and {prime**4}')
