"""Exact schedule checks for the position-only geodesic delay theorem.

Usage from the project root:
    python research/frontier/twelve.py
    python research/frontier/twelve.py --dimension 3 --times 0 1 2 3 4 5 6 7 8 9 11

Time labels are exact rationals. The criterion assumes the physical window is
strictly shorter than the injectivity radius, with known observation times.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement


def reversal_rank(times, center_sum):
    """Rank by graph elimination for equalities f(t)=f(center_sum-t)."""
    components = {}

    def root(x):
        while x != components.setdefault(x, x):
            x = components[x]
        return x

    rank = 0
    for t in times:
        a, b = root(t), root(center_sum-t)
        if a != b:
            components[a] = b
            rank += 1
    return rank


def test(times, dimension):
    """Return minimum reversal rank and the two generic guarantees."""
    if dimension < 2 or not times or len(times) != len(set(times)):
        raise ValueError("use dimension at least two and nonempty distinct times")
    d = 2*dimension-1
    counts = Counter(a+b for a, b in combinations_with_replacement(times, 2))
    n = len(times)
    ranks = [reversal_rank(times, c) for c in counts]
    for count, rank in zip(counts.values(), ranks):
        if count + rank != n:
            raise ArithmeticError("rank does not agree with the unordered-pair formula")
    worst = min(ranks)
    return worst, n > 2*d and worst > d, n > 2*d+1 and worst > d+1


def joint_embedding(times, dimension):
    """Theorem 5 at a prescribed schedule with unknown constant speed."""
    rank = test(times, dimension)[0]
    return len(times) > 4*dimension and rank > 2*dimension


def centered_polynomial(times):
    """Coefficients of the monic node polynomial in descending order."""
    mean = Fraction(sum(times), len(times))
    coefficients = [1]
    for t in times:
        coefficients.append(0)
        for i in range(len(coefficients)-1, 0, -1):
            coefficients[i] -= (t-mean)*coefficients[i-1]
    return coefficients


def separation_power(coefficients):
    """Theorem 4 for a centered polynomial of odd degree."""
    n = len(coefficients)-1
    if n % 2 == 0 or coefficients[1] != 0:
        raise ValueError("use an odd number of centered ticks")
    for j in range(3, n+1, 2):
        if coefficients[j]:
            return n-3+j
    return None


def check_drops(coefficients):
    """Reduce odd monomials modulo the unscaled polynomial.

    An x^j term in the remainder of x^l gains a factor h^(l-j) on
    scaling all nodes by h. Check every possible leading even term.
    """
    n = len(coefficients)-1
    power = separation_power(coefficients)
    if power is None:
        raise ValueError("use an asymmetric pattern")
    s = power-(n-3)
    # Start with x^(n-1) and multiply by x followed by one reduction.
    remainder = [0]*(n-1)+[1]
    for degree in range(n, 2*n):
        high = remainder[-1]
        remainder = [0] + remainder[:-1]
        for j in range(n):
            remainder[j] -= high*coefficients[n-j]
        if degree % 2:
            for j in range(0, n, 2):
                if degree-j <= s:
                    expected = -coefficients[s] if degree-j == s else 0
                    if remainder[j] != expected:
                        raise ArithmeticError((degree, j, remainder[j], expected))


def check_powers():
    for ticks, expected in [
        ((*range(10), 11), 11),
        ((0, 1, 2, 4, 5, 9, 11, 12, 13, 14, 17), 13),
    ]:
        polynomial = centered_polynomial(ticks)
        if separation_power(polynomial) != expected:
            raise ArithmeticError(ticks)
        check_drops(polynomial)

    # Exact existence witnesses for all five powers. Opposite signs on
    # each side of the eleven integer roots certify eleven real roots.
    for s in range(3, 12, 2):
        polynomial = centered_polynomial(range(-5, 6))
        polynomial[s] += Fraction(1, 10**6)
        values = []
        for k in range(-6, 6):
            x = Fraction(2*k+1, 2)
            y = 0
            for a in polynomial:
                y = x*y + a
            values.append(y)
        if any(a*b >= 0 for a, b in zip(values, values[1:])):
            raise ArithmeticError("real-root certificate failed")
        if separation_power(polynomial) != 8+s:
            raise ArithmeticError("incorrect separation power")
        check_drops(polynomial)
    print("Verified node polynomial examples for powers 11, 13, 15, 17, 19.")


def examples():
    # The first ten ticks are the same in these two nonuniform designs.
    asymmetric = (*range(10), 11)
    robust = (*range(10), 11, 13)
    for times, expected in [
        (tuple(range(11)), (5, False, False)),
        (asymmetric, (6, True, False)),
        (tuple(range(12)), (6, True, False)),
        (tuple(range(13)), (6, True, False)),
        (robust, (7, True, True)),
        (tuple(range(14)), (7, True, True)),
    ]:
        result = test(times, 3)
        if result != expected:
            raise ArithmeticError((times, result, expected))
        print(times, 'rank, fixed, interval', result)

    # Every deletion of one tick still works at a prescribed scale.
    for design in [(*range(6), *range(7, 13)), robust]:
        if not all(test(t, 3)[1] for t in combinations(design, 11)):
            raise ArithmeticError("single-erasure guarantee")
    if any(test(t, 3)[2] for t in combinations(range(13), 12)):
        raise ArithmeticError("an unexpectedly short 12-tick interval design")
    print("Both 12-tick designs tolerate one known erasure at fixed scale.")
    print("No 12 of 13 consecutive ticks pass the interval test.")
    if (joint_embedding(robust, 3) or joint_embedding(range(13), 3)
            or not joint_embedding((*range(12), 13), 3)
            or not joint_embedding(range(14), 3)):
        raise ArithmeticError("unknown constant speed criterion")
    print("Joint recovery passes for 0 through 11 then 13, and 0 through 13.")

    # Separate check against reflection of each 11-point schedule.
    designs = 0
    for t in combinations(range(15), 11):
        symmetric = tuple(t[0]+t[-1]-x for x in reversed(t)) == t
        if test(t, 3)[1] == symmetric:
            raise ArithmeticError(t)
        designs += 1
    print("Checked reflection criterion for", designs, "11-point designs.")
    check_powers()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--dimension", type=int, default=3)
    parser.add_argument("--times", type=Fraction, nargs="+")
    args = parser.parse_args()
    if args.times is None:
        examples()
    else:
        rank, fixed, interval = test(args.times, args.dimension)
        print("Minimum reversal rank", rank)
        print("Generic embedding for a fixed scale", fixed)
        print("Generic embedding throughout a prescribed scale interval", interval)
        print("Generic joint embedding with unknown constant speed",
              joint_embedding(args.times, args.dimension))
        if fixed and len(args.times) == 4*args.dimension-1:
            print("Theorem 4 separation power",
                  separation_power(centered_polynomial(args.times)))
