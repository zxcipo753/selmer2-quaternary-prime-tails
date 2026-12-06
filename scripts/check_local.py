"""Exact checks for the normal coordinates and numerical exponents in the note.

Run with Python 3.8 or later. Only the standard library is used.
"""

from fractions import Fraction
from itertools import permutations, product
from math import log, sqrt
from random import Random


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


def quartic_disc(form):
    a, b, c, d, e = form
    i = 12*a*e - 3*b*d + c*c
    j = 72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3
    quotient, remainder = divmod(4*i**3 - j*j, 27)
    assert remainder == 0
    return quotient


def cubic_disc(form):
    a, b, c, d = form
    return b*b*c*c - 4*a*c**3 - 4*b**3*d - 27*a*a*d*d + 18*a*b*c*d


def symmetric_matrix(rng, radius):
    result = [[0] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(i, 4):
            result[i][j] = result[j][i] = rng.randint(-radius, radius)
    return result


def restriction(matrix, v, pivot):
    """Restrict to the three columns e_i - v_i e_pivot, with v_pivot = 1."""
    ix = [i for i in range(4) if i != pivot]
    return [[matrix[i][j] - v[i] * matrix[pivot][j] - v[j] * matrix[i][pivot]
             + v[i] * v[j] * matrix[pivot][pivot] for j in ix] for i in ix]


def projective_charts(p):
    for pivot in range(4):
        for tail in product(range(p), repeat=3 - pivot):
            yield pivot, [0] * pivot + [1] + list(tail)


def check_chart(p, pivot, v, scalar, normal):
    b = [[scalar*v[i]*v[j] + p*normal[i][j] for j in range(4)] for i in range(4)]
    pencil = pencil_coefficients(A, b)
    normalized = [p * pencil[0], pencil[1]]
    for k in range(2, 5):
        value, remainder = divmod(pencil[k], p**(k - 1))
        assert remainder == 0
        normalized.append(value)
    cubic = pencil_coefficients(restriction(A, v, pivot), restriction(normal, v, pivot))
    assert (normalized[0] % p, *[x % p for x in normalized[1:]]) == (
        0, *[scalar*x % p for x in cubic])
    disc = quartic_disc(normalized)
    assert quartic_disc(pencil) == p**6 * disc
    assert disc % p == scalar**6 * cubic[0]**2 * cubic_disc(cubic) % p
    isotropic = sum(v[i] * v[3 - i] for i in range(4)) % p == 0
    assert (cubic[0] % p == 0) == isotropic
    return isotropic


def check_normal_coordinates():
    rng = Random(20261206)
    for p in (5, 7, 11, 13):
        cases = isotropic_lines = 0
        for pivot, v in projective_charts(p):
            # Integer lifts include carries in the chosen chart. Test rank zero too.
            for i in range(4):
                if i != pivot:
                    v[i] += p * rng.randint(-2, 2)
            for scalar in (0, rng.randint(1, p-1) + p*rng.randint(-2,2)):
                isotropic = check_chart(p, pivot, v, scalar, symmetric_matrix(rng, p))
                cases += 1
            isotropic_lines += isotropic
        assert isotropic_lines == (p + 1)**2  # the split projective quadric
        print(f'p={p}: {cases} coefficient/discriminant checks; {isotropic_lines} isotropic lines')


def check_small_box():
    # Every rank <= 1 residue exactly once, in translated cubes of side p.
    for p in (5, 7):
        vectors = list(projective_charts(p))
        for offset in (-p//2, 1):
            zeros = divisible = 0
            for i, (_, v) in enumerate(vectors):
                for c in range(0 if i == 0 else 1, p):
                    b = [[offset + ((c*x*y-offset) % p) for y in v] for x in v]
                    disc = quartic_disc(pencil_coefficients(A, b))
                    assert disc % p**6 == 0
                    zeros += disc == 0
                    divisible += disc % p**7 == 0
            print(f'p={p}, cube starts at {offset}: {divisible}/{p**4} with p^7 | D, including {zeros} with D=0')


def demonicize(pencil, leading):
    coeffs = [leading, pencil[1]]
    for k in range(2, 5):
        value, remainder = divmod(pencil[k], leading**(k-1))
        assert remainder == 0
        coeffs.append(value)
    return coeffs


def check_coprime_progressions():
    rng = Random(48307)
    cases = 0
    for p in (5, 11, 17):
        for m in (1, 2, 7, 2*7):
            a = p*m
            for _ in range(25):
                v = [1] + [rng.randrange(p) for _ in range(3)]
                w = [rng.randrange(m) for _ in range(4)]
                c = rng.randrange(p)
                e = symmetric_matrix(rng, 3*p)
                extra = symmetric_matrix(rng, p)
                # The actual integral matrix has local level a, with independent CRT data.
                b = [[(m*(e[i][j]*p+c*v[i]*v[j]) + p*w[i]*w[j])
                      for j in range(4)] for i in range(4)]
                pencil = pencil_coefficients(A, b)
                disc = quartic_disc(demonicize(pencil, a))
                assert quartic_disc(pencil) == a**6 * disc
                # Translate Z in B=B0+mZ by p L_v, which need not lie in p^2 Z^10.
                translation = rng.randrange(1, p)
                moved = [[b[i][j] + m*p*(translation*v[i]*v[j]+p*extra[i][j])
                          for j in range(4)] for i in range(4)]
                assert quartic_disc(demonicize(pencil_coefficients(A, moved), a)) % p == disc % p
                cases += 1
    print(f'{cases} CRT progression, level-a normalization and p L_v translation checks.')


def check_exponents_and_weak_point():
    alpha = Fraction(1392, 10000)
    assert Fraction(1, 6) - alpha == Fraction(103, 3750)
    assert (Fraction(1, 6) - alpha)/alpha == Fraction(103, 522)
    eta = Fraction(1, 12)  # the lower endpoint of the stated middle band
    delta, kappa, theta = eta/1000, eta/1000000, eta/1000000
    assert kappa + 6*theta < delta/6
    assert kappa + 6*theta + Fraction(20, 3)*delta < eta/10
    h = sqrt(3)/2
    u, v = (1+h)/(2*h), (1-h)/(2*h)
    beta = u*log(u) - v*log(v)
    c = 1/(6*(1-beta/log(2)))
    print(f'BSTTTZ exponent {c:.12f}; half {c/2:.12f}')
    for p in (5, 7, 11, 13, 17):
        z = p*p
        b = [[z,0,0,0],[0,1,2,0],[0,2,1,0],[0,0,0,1]]
        disc = quartic_disc(pencil_coefficients(A, b))
        assert disc == 16*z*(1-z)**2*(9-z)**2
        assert disc % (p*p) == 0 and disc % (p**3) != 0 and 1296 % p != 0
    print('Weak smooth-locus examples and rational cutoff inequalities passed.')


if __name__ == '__main__':
    check_normal_coordinates()
    check_small_box()
    check_coprime_progressions()
    check_exponents_and_weak_point()
