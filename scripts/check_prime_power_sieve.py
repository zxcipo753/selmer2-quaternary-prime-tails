"""Exact finite checks for the prime-power local measures, conductor bounds, and eigenline counts, using only the standard library."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import gcd
from itertools import permutations


A = [[int(i + j == 3) for j in range(4)] for i in range(4)]


def pencil_coefficients(left, right):
    """Coefficients in order x^n, x^(n-1)y, ..., y^n, by Leibniz."""
    n = len(left)
    result = [0] * (n + 1)
    for perm in permutations(range(n)):
        inversions = sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        term = [(-1) ** inversions]
        for i, j in enumerate(perm):
            updated = [0] * (len(term) + 1)
            for power, coeff in enumerate(term):
                updated[power] += coeff * left[i][j]
                updated[power + 1] += coeff * right[i][j]
            term = updated
        for k, coeff in enumerate(term):
            result[k] += coeff
    return result


def det3(matrix):
    (a, b, c), (d, e, f), (g, h, i) = matrix
    return a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)


def transpose(matrix):
    return list(zip(*matrix))


def multiply(left, right):
    return [[sum(a*b for a, b in zip(row, column)) for column in transpose(right)]
            for row in left]


def det4(matrix):
    return sum((-1)**j * value * det3([row[:j]+row[j+1:] for row in matrix[1:]])
               for j, value in enumerate(matrix[0]))


def legendre(a, p):
    symbol = pow(a % p, (p - 1) // 2, p)
    return -1 if symbol == p - 1 else symbol


def check_prime_fourier():
    """Enumerate the rank-one support itself, including zero exactly once."""
    total = 0
    for p in (3, 5, 7):
        nonsquare = next(t for t in range(2, p) if legendre(t, p) < 0)
        matrices = set()
        for w in product(range(p), repeat=4):
            for t in (1, nonsquare):
                matrices.add(tuple(t * w[i] * w[j] % p
                                   for i in range(4) for j in range(i, 4)))
        assert len(matrices) == p ** 4
        for diagonal in combinations_with_replacement((0, 1, nonsquare), 4):
            r = sum(v != 0 for v in diagonal)
            sqclass = 1
            for v in diagonal:
                if v:
                    sqclass *= v
            expected = Fraction(0) if r % 2 else Fraction(
                legendre((-1) ** (r // 2) * sqclass, p), p ** (r // 2))
            for unit in range(1, p):
                histogram = Counter(unit * sum(h * b[i] for h, i in
                                               zip(diagonal, (0, 4, 7, 9))) % p
                                    for b in matrices)
                assert len({histogram[i] for i in range(1, p)}) == 1
                assert Fraction(histogram[0] - histogram[1], p ** 4) == expected
                total += 1
    return total


def check_prime_powers():
    """Fourier mass from the uniform/delta/lift mixture, and its bad-prime bounds."""
    total = 0
    for p in (3, 5, 7):
        for e in range(1, 7):
            modulus = p ** e
            for valuations in combinations_with_replacement(range(e + 2), 4):
                rank = valuations.count(0)
                vdet = sum(valuations)
                content = min(valuations)
                for unit in (1, next(n for n in range(2, p) if legendre(n, p) < 0)):
                    reduced_det = unit if rank else 1
                    first = Fraction(0) if rank % 2 else Fraction(
                        legendre((-1) ** (rank // 2) * reduced_det, p),
                        p ** (rank // 2))
                    uniform_char = int(content >= e)
                    if e == 1:
                        alpha = first
                    elif e % 2:
                        mass = Fraction(1, p ** (2 * (e - 1)))
                        alpha = (1 - mass) * uniform_char + mass * first
                    else:
                        mass = Fraction(1, modulus ** 2)
                        alpha = (1 - mass) * uniform_char + mass
                    scaled = alpha * modulus ** 2
                    assert abs(scaled) <= p ** (vdet // 2)
                    assert modulus * abs(alpha) <= p ** min(e, content)
                    if rank == 4:
                        assert scaled == legendre(unit, p) ** e
                    if rank == 2:
                        assert abs(alpha) <= Fraction(1, modulus)
                    total += 1
    return total


def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    result = 1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result *= -1
        if a % 4 == n % 4 == 3:
            result *= -1
        a, n = n % a, a
    return result if n == 1 else 0


def check_conductors():
    samples = 0
    for d in (-30, -15, -7, -6, -3, -2, -1, 2, 3, 5, 6, 15, 30):
        conductor = abs(d if d % 4 == 1 else 4 * d)
        for q in range(1, 180, 2):
            if gcd(q, d) == 1:
                assert jacobi(d, q) == jacobi(d, q + 2 * conductor)
                # Modulus one is allowed. Squaring an odd modulus kills its sign.
                assert jacobi(d, q * q) == 1
                samples += 1
        assert any(jacobi(d, q) == -1 for q in range(1, 2 * conductor + 2, 2))
    return samples


def check_geometry():
    zero = [[2 * int(i == j and i < 3) for j in range(4)] for i in range(4)]
    square = [[2, 2, 0, 0], [2, 4, 0, 0], [0, 0, 6, 0], [0, 0, 0, 24]]
    identity = [[int(i == j) for j in range(4)] for i in range(4)]
    assert det4(zero) == 0 and zero[0][0] * zero[1][1] * zero[2][2] == 8
    assert det4(square) == 24 ** 2
    assert all(sum(h[i][3 - i] for i in range(4)) == 0 for h in (zero, square))
    assert pencil_coefficients(identity, [[-x for x in row] for row in square]) == [
        1, -36, 328, -984, 576]
    # A self-adjoint nonsplit repeated quadratic with two Jordan blocks over its
    # splitting field. In hyperbolic block coordinates the lower block is M^t.
    rev = [[0, 1], [1, 0]]
    for d in (2, 3, 5):
        m = [[0, d], [1, 0]]
        bot = multiply(multiply(rev, [list(col) for col in zip(*m)]), rev)
        t = [m[i] + rev[i] for i in range(2)] + [[0, 0] + row for row in bot]
        at = multiply(A, t)
        assert at == [list(col) for col in zip(*at)]
        g = multiply(t, t)
        for i in range(4):
            g[i][i] -= d
        assert not any(value for row in multiply(g, g) for value in row)
        assert g[0][2] * g[1][3] - g[0][3] * g[1][2] != 0
        assert all(g[i][j] == 0 for i in (2, 3) for j in range(4))
    # The two branch quadratics give precisely -4q times the ruling determinant.
    for a, b, c in product(range(-3, 4), repeat=3):
        for t in range(-3, 4):
            assert (2 * a * t + b) ** 2 - 4 * a * (a * t * t + b * t + c) == b*b - 4*a*c


def check_ranges():
    rat = Fraction
    old = min(rat(8, 69), rat(5, 42))
    elementary = min(rat(1, 8), rat(4, 33), rat(3, 25))
    final = min(rat(1, 8), rat(1, 7), rat(10, 81))
    a = rat(87, 625)
    assert old < elementary < final < rat(1, 8) < a < rat(1, 7)
    assert (4*a-rat(1, 2), rat(7, 3)*a-rat(1, 3), rat(27, 10)*a-rat(1, 3)) == (
        rat(71, 1250), -rat(16, 1875), rat(797, 18750))
    assert 3*a-rat(5, 12) == rat(7, 7500)
    assert a - rat(5, 36) == rat(7, 22500)
    assert 3 - 1 / (3*a) == rat(158, 261)
    assert (rat(7, 3) + rat(16, 261))*a == rat(1, 3)
    # Normalized short-relation averages for V'=min(r,c P^(1/3)).
    for s in (rat(9, 10), rat(1), rat(2)):
        assert max((9-s)/3-3, (5-s)/3-2, (3-s)/3-1) == -s/3


if __name__ == "__main__":
    print("Finite-field transforms:", check_prime_fourier())
    print("Prime-power spectral and valuation checks:", check_prime_powers())
    print("Signed odd-modulus conductor checks:", check_conductors())
    check_geometry()
    check_ranges()
    print("Trace geometry, nonsplit repeated roots, branch and exponent identities passed.")
