"""Integer checks for the joint ruling covariant and the coprime sieve."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from random import Random

def symmetric_matrix(rng, radius):
    result = [[0] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(i, 4):
            result[i][j] = result[j][i] = rng.randint(-radius, radius)
    return result


def det3(matrix):
    (a, b, c), (d, e, f), (g, h, i) = matrix
    return a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)


def invariants(f):
    a, b, c, d, e = f
    return (12*a*e - 3*b*d + c*c,
            72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3)


def ruling_quartic(matrix, family):
    basis = [[int(i == j) for j in range(4)] for i in range(4)]
    e1, e2, e3, e4 = basis
    minus_e3 = [-x for x in e3]
    v, w = ((e1, minus_e3), (e2, e4)) if family == 1 else ((e1, e2), (minus_e3, e4))

    def pairing(x, y):
        return sum(x[i]*matrix[i][j]*y[j] for i, j in product(range(4), repeat=2))

    def quadratic(x, y):
        return (pairing(x[0], y[0]), pairing(x[0], y[1])+pairing(x[1], y[0]),
                pairing(x[1], y[1]))

    left, middle, right = quadratic(v, v), quadratic(v, w), quadratic(w, w)
    coeffs = [0]*5
    for i, j in product(range(3), repeat=2):
        coeffs[i+j] += left[i]*right[j] - middle[i]*middle[j]
    return coeffs


METRIC = ((0, 0, 2), (0, -1, 0), (2, 0, 0))


def transpose(matrix):
    return list(zip(*matrix))


def multiply(left, right):
    return [[sum(a*b for a, b in zip(row, column)) for column in transpose(right)]
            for row in left]


def biform(matrix):
    coeffs = [[0]*3 for _ in range(3)]
    signs = (1, 1, -1, 1)
    for i, j in product(range(4), repeat=2):
        coeffs[i//2+j//2][i%2+j%2] += signs[i]*signs[j]*matrix[i][j]
    return coeffs


def gram_six(quartic):
    a, b, c, d, e = quartic
    lift = ((6*a, 3*b, c), (3*b, 4*c, 3*d), (c, 3*d, 6*e))
    return multiply(lift, METRIC)


def verify_gram():
    rng = Random(65013)
    for _ in range(400):
        matrix = symmetric_matrix(rng, 16)
        coeffs = biform(matrix)
        op = multiply(coeffs, METRIC)
        adjoint = multiply(transpose(coeffs), METRIC)
        left, right = multiply(op, adjoint), multiply(adjoint, op)
        scalar = 2*sum(left[i][i] for i in range(3))
        grams = []
        for family, expected in enumerate((left, right), start=1):
            quartic = [4*v for v in ruling_quartic(matrix, family)]
            first, second = invariants(quartic)
            gram = gram_six(quartic)
            grams.append(gram)
            for i, j in product(range(3), repeat=2):
                assert gram[i][j] + scalar*(i == j) == 6*expected[i][j]
            for t in (-2, 0, 1, 3):
                char_matrix = [[6*t*(i == j) - gram[i][j] for j in range(3)]
                               for i in range(3)]
                assert det3(char_matrix) == 216*t**3 - 72*first*t - 8*second
        assert multiply(grams[0], op) == multiply(op, grams[1])

    # The tangent to y^2=(x+1)(x+4)(x+9) at (0,6).
    slope = Fraction(49, 12)
    x_double = slope*slope - 14
    assert x_double == Fraction(385, 144)
    assert 9*x_double+42 == Fraction(1057, 16)
    for a in (1, 4, 9):
        assert ((6-a*slope)/a)**2 == x_double+a


def lines_in_two(p):
    return [((1, k), (0, 1)) for k in range(p)] + [((0, 1), (-1, 0))]


def tensor(s, t):
    return (s[0]*t[0], s[0]*t[1], -s[1]*t[0], s[1]*t[1])


def verify_annihilators(p):
    indices = list(combinations(range(4), 2))
    low_rank_lines = Counter()
    for ((s, s_next), (t, t_next)) in product(lines_in_two(p), repeat=2):
        u, v, w = tensor(s, t), tensor(s_next, t), tensor(s, t_next)
        basis = [[(u[i]*u[j], u[i]*v[j]+v[i]*u[j], u[i]*w[j]+w[i]*u[j])
                  for j in range(4)] for i in range(4)]
        residues = set()
        for c, b, d in product(range(p*p), range(p), range(p)):
            h = [[(c*x + p*(b*y+d*z)) % (p*p) for x, y, z in row] for row in basis]
            key = tuple(h[i][j] for i in range(4) for j in range(i, 4))
            residues.add(key)
            assert sum(h[i][3-i] for i in range(4)) % (p*p) == 0
            if c % p:
                for (i, j), (k, m) in product(indices, repeat=2):
                    assert (h[i][k]*h[j][m] - h[i][m]*h[j][k]) % (p*p) == 0
            elif any(key):
                low_rank_lines[key] += 1
        assert len(residues) == p**4
    assert max(low_rank_lines.values()) <= 2
    return (p+1)**2 * p**4


def projective_points(p):
    for i in range(4):
        for tail in product(range(p), repeat=3-i):
            yield (0,)*i+(1,)+tail


def verify_rank_transform(p):
    points = list(projective_points(p))
    for rank in range(5):
        for nonzero in range(1, p):
            diagonal = ([1]*(rank-1)+[nonzero]) if rank else []
            roots = sum(sum(a*x*x for a, x in zip(diagonal, v)) % p == 0 for v in points)
            coefficient = 1 + p*roots - len(points)
            assert abs(coefficient) == (0 if rank % 2 else p**(4-rank//2))
            if rank == 4:
                sign = 1 if pow(nonzero, (p-1)//2, p) == 1 else -1
                assert coefficient == sign*p*p


def det4(matrix):
    return sum((-1)**j * value * det3([row[:j]+row[j+1:] for row in matrix[1:]])
               for j, value in enumerate(matrix[0]))


def symbol(value, prime):
    residue = pow(value % prime, (prime-1)//2, prime)
    return -1 if residue == prime-1 else residue


def verify_square_sieve():
    rng = Random(78102)
    checked = 0
    for p in (3, 5, 7, 11):
        lines = lines_in_two(p)
        for _ in range(80):
            s, s_next = rng.choice(lines)
            t, t_next = rng.choice(lines)
            u, v, w = tensor(s, t), tensor(s_next, t), tensor(s, t_next)
            c, b, d = (rng.randrange(p*p) for _ in range(3))
            offset = symmetric_matrix(rng, 3)
            h = [[c*u[i]*u[j]+p*(b*(u[i]*v[j]+v[i]*u[j])+d*(u[i]*w[j]+w[i]*u[j]))
                  + p*p*offset[i][j] for j in range(4)] for i in range(4)]
            h[0][3] = h[3][0] = -h[1][2]
            for omit_i, omit_j in product(range(4), repeat=2):
                minor = [row[:omit_j]+row[omit_j+1:] for i, row in enumerate(h)
                         if i != omit_i]
                assert det3(minor) % p**4 == 0
            assert det4(h) % p**6 == 0
            checked += 1
    for ell in (3, 5, 7):
        # Fix eight coordinates, sum over the free h_11 in the trace-zero slice.
        tuples = product(range(ell), repeat=8) if ell == 3 else (
            [rng.randrange(ell) for _ in range(8)] for _ in range(400))
        for b, c, d, e, f, g, h, k in tuples:
            matrix = [[0, b, c, d], [b, e, -d, f], [c, -d, g, h], [d, f, h, k]]
            cofactor = det3([row[1:] for row in matrix[1:]])
            intercept = det4(matrix)
            if cofactor % ell:
                assert sum(symbol(intercept+a*cofactor, ell) for a in range(ell)) == 0
    return checked


def verify_planes():
    rng = Random(276611)
    for _ in range(1600):
        u, v = ([rng.randint(-20, 20) for _ in range(4)] for _ in range(2))
        p12, p13, p14, p23, p24, p34 = [u[i]*v[j]-u[j]*v[i]
                                         for i, j in combinations(range(4), 2)]
        d = 2*(u[0]*u[3]-u[1]*u[2])
        e = u[0]*v[3]+v[0]*u[3]-u[1]*v[2]-v[1]*u[2]
        f = 2*(v[0]*v[3]-v[1]*v[2])
        delta = d*f-e*e
        assert (p14-p23)**2-4*p12*p34 == -delta
        assert (p14+p23)**2-4*p13*p24 == -delta
        x, y, z = (rng.randint(-20, 20) for _ in range(3))
        trace, determinant = d*x+2*e*y+f*z, x*z-y*y
        assert (2*delta*z-d*trace)**2 + 4*delta*(d*y+e*z)**2 == (
            d*d*(trace*trace-4*delta*determinant))


if __name__ == "__main__":
    verify_gram()
    verify_planes()
    checked = verify_square_sieve()
    for prime in (3, 5, 7, 11):
        verify_rank_transform(prime)
    tested = sum(verify_annihilators(p) for p in (3, 5))
    assert Fraction(3, 9) == 2*Fraction(1, 6)
    assert 3*Fraction(87, 625)-Fraction(1, 3) == Fraction(158, 1875)
    assert Fraction(87, 625)-Fraction(5, 36) == Fraction(7, 22500)
    signed_end = Fraction(8, 69)
    other_end = Fraction(5, 42)
    assert Fraction(1, 9) < signed_end < other_end < Fraction(87, 625)
    assert Fraction(23, 8)*signed_end == Fraction(1, 3)
    assert Fraction(7, 2)*other_end == Fraction(5, 12)
    assert Fraction(7, 2)*Fraction(87, 625)-Fraction(5, 12) == Fraction(529, 7500)
    assert Fraction(23, 8)*Fraction(87, 625)-Fraction(1, 3) == Fraction(1003, 15000)
    print(f"400 Gram pairs; 1600 plane identities; 4 finite-field transforms; "
          f"{tested} marked annihilator residues; {checked} lifted minor tests; "
          f"trace-zero character sums and exact exponent checks passed.")
