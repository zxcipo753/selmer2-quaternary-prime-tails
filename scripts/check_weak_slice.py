"""Exact arithmetic for the marked smooth weak-multiple slice. Standard library."""

from itertools import product
from math import comb
from random import Random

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


def quartic_disc(form):
    a, b, c, d, e = form
    i = 12*a*e - 3*b*d + c*c
    j = 72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3
    quotient, remainder = divmod(4*i**3 - j*j, 27)
    assert remainder == 0
    return quotient


def symmetric_matrix(rng, radius):
    result = [[0] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(i, 4):
            result[i][j] = result[j][i] = rng.randint(-radius, radius)
    return result


def add(left, scale, right):
    return [[x + scale*y for x, y in zip(row, other)] for row, other in zip(left, right)]


def congruence(matrix, basis):
    dim = len(matrix)
    return [[sum(basis[k][i]*matrix[k][m]*basis[m][j]
                 for k in range(dim) for m in range(dim))
             for j in range(dim)] for i in range(dim)]


def invariants(f):
    a, b, c, d, e = f
    return (12*a*e - 3*b*d + c*c,
            72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3)


def det3(matrix):
    (a, b, c), (d, e, f), (g, h, i) = matrix
    return a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)


def marked(matrix, p):
    rho = -matrix[0][3]
    numerator = add(matrix, rho, A)
    m, n = [], []
    for i in range(4):
        m_row, n_row = [], []
        for j in range(4):
            divisor = p**(int(i == 0) + int(j == 0))
            assert (p*A[i][j]) % divisor == numerator[i][j] % divisor == 0
            m_row.append(p*A[i][j]//divisor)
            n_row.append(numerator[i][j]//divisor)
        m.append(m_row)
        n.append(n_row)
    return rho, m, n


def two_planes(p, m):
    # Each hyperplane contains the radical span(e2,e3); enumerate its quotient line.
    for x, y in [(1, y) for y in range(p)] + [(0, 1)]:
        if (m[0][0]*x*x + 2*m[0][3]*x*y + m[3][3]*y*y) % p == 0:
            yield x, y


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


def rulings(p, matrix, scale):
    # s=(1,p*i), t=(1,p*j) both project to e1 in their respective factors.
    # Vectors are flattened by [[x1,x2],[-x3,x4]].
    for i in range(-2, 3):
        a = p*i
        for v, w in (((1, 0, -a, 0), (0, 1, 0, a)),
                     ((1, a, 0, 0), (0, 0, -1, a))):
            def val(x, y):
                return sum(x[k]*matrix[k][m]*y[m] for k in range(4) for m in range(4))
            minor = val(v, v)*val(w, w) - val(v, w)**2
            assert minor % (scale*p*p) == 0


def run_pencil_checks():
    rng = Random(16321)
    count, smooth_count, exact_two, at_least_three = 0, 0, 0, 0
    for p in (5, 7, 11, 13):
        for q in (1, 6, 17):
            for _ in range(50):
                matrix = symmetric_matrix(rng, 2*p)
                # q divides B modulo all its prime factors, up to a rank-one term.
                v = [rng.randint(-4, 4) for _ in range(4)]
                matrix = [[q*x + v[i]*v[j] for j, x in enumerate(row)]
                          for i, row in enumerate(matrix)]
                # Choose multiples of p or p^2 by CRT without changing B mod q.
                for j, modulus in enumerate((p*p, p, p)):
                    matrix[0][j] += q*((-matrix[0][j]*pow(q, -1, modulus)) % modulus)
                    matrix[j][0] = matrix[0][j]
                rho, m, n = marked(matrix, p)
                assert list(two_planes(p, m)) == [(1, 0), (0, 1)]
                old, new = pencil_coefficients(A, matrix), pencil_coefficients(m, n)
                assert new[0] == p*p and new[1] % p == 0
                # Independently compute p^-2 F(p*x+rho*y,y) coefficient by coefficient.
                for j, value in enumerate(new):
                    transformed = sum(old[k]*comb(4 - k, 4 - j)*rho**(j-k)
                                      for k in range(j+1)) * p**(4-j)
                    assert p*p*value == transformed
                assert invariants(old) == invariants(new)
                assert quartic_disc(new) % (p*p) == 0
                integral_scales = (1, p, p, p*p)
                neighbour = [[x*integral_scales[i]*integral_scales[j]//(p*p)
                              for j, x in enumerate(row)] for i, row in enumerate(matrix)]
                assert pencil_coefficients(A, neighbour) == old
                for family in (1, 2):
                    covariant = ruling_quartic(matrix, family)
                    expected_i, expected_j = invariants(old)
                    assert invariants(covariant) == (expected_i, -expected_j)
                    assert all(x % q == 0 for x in covariant)
                    assert [p*p*x for x in ruling_quartic(neighbour, family)] == [
                        p**j*x for j, x in enumerate(covariant)]
                shifted = pencil_coefficients(A, add(matrix, rho, A))
                d, e, g = matrix[1][1], matrix[1][2]+rho, matrix[2][2]
                assert all((x-y) % p == 0 for x, y in
                           zip(shifted, [1, 2*e, e*e-d*g, 0, 0]))
                lower = [row[1:] for row in add(matrix, rho, A)[1:]]
                if d*g*(e*e-d*g)*det3(lower) % p:
                    smooth_count += 1
                    discriminant = quartic_disc(old)
                    if discriminant:
                        at_root = add(neighbour, rho, A)
                        upper = [row[:3] for row in at_root[:3]]
                        drops_rank = det3(upper) % p == 0
                        assert (discriminant % p**3 == 0) == drops_rank
                        exact_two += int(not drops_rank)
                        at_least_three += int(drops_rank)
                    # Equality is now sensitive to one p-adic digit of c11.
                    unit = rng.randrange(1, p)
                    altered = [row[:] for row in matrix]
                    altered[0][0] += p*unit
                    old_det = shifted[-1]
                    new_det = pencil_coefficients(A, add(altered, rho, A))[-1]
                    assert (new_det-old_det) % (p*p) == p*unit*det3(lower) % (p*p)
                    assert quartic_disc(pencil_coefficients(A, altered)) % (p*p) != 0
                rulings(p, matrix, q)
                # Vary both projective directions of the kernel by integral isometries.
                j, k = rng.randrange(1, p), rng.randrange(1, p)
                basis = [[1,0,0,0], [k,1,0,0], [-j,0,1,0], [j*k,j,-k,1]]
                assert congruence(A, basis) == A
                assert pencil_coefficients(A, congruence(matrix, basis)) == old
                # In the marked fibre two distinct shifts cannot both have rank <=1 mod q.
                for ell in (2, 3) if q == 6 else (17,) if q == 17 else ():
                    def rank_at_most_one(mat):
                        return all((mat[i][k]*mat[j][l]-mat[i][l]*mat[j][k]) % ell == 0
                                   for i in range(4) for j in range(i) for k in range(4) for l in range(k))
                    assert [j for j in range(ell) if rank_at_most_one(add(matrix, j, A))] == [0]
                count += 1
    print(f'{count} marked integral pencils passed, including {smooth_count} smooth one-digit perturbations.')
    print(f'Fixed-A neighbour: {exact_two} exact-square cases have rank 3; '
          f'{at_least_three} nonzero-discriminant higher-valuation cases have rank 2.')


def run_obstruction_check():
    b = [[49,0,0,0], [0,5,0,5], [0,0,10,5], [0,5,5,15]]
    old = pencil_coefficients(A, b)
    assert old == [1,0,-785,2450,18375]
    assert quartic_disc(old) % 49 == 0 and quartic_disc(old) % 343 != 0
    assert quartic_disc(old) % 17 != 0 and quartic_disc(old) % 31 != 0
    new = pencil_coefficients(*marked(b, 7)[1:])
    assert new == [49,0,-785,350,375]
    assert {sum(x*s**(4-j)*t**j for j, x in enumerate(new)) % 5
            for s, t in product(range(5), repeat=2)} == {0,4}

    def divides_mod_p(polynomial, monic, p):
        work = polynomial[:]
        for i in range(len(work) - len(monic) + 1):
            coefficient = work[i]
            for j, term in enumerate(monic):
                work[i+j] = (work[i+j] - coefficient*term) % p
        return not any(work)

    for p, linear_count in ((17, 0), (31, 1)):
        assert sum(divides_mod_p(old, [1, a], p) for a in range(p)) == linear_count
        assert not any(divides_mod_p(old, [1, a, b], p)
                       for a, b in product(range(p), repeat=2))
    print('Explicit S4 example: verified the two cycle types and the obstruction modulo 5.')


def run_density_checks():
    # Given d,e,g with nonzero determinant, the coefficient of c44 is a unit.
    # Exhaustively check triples and c44 for fixed cross entries f,h in this block.
    for p in (5, 7, 11, 13):
        total_triples, total_good = 0, 0
        f, h = p-2, p-3
        for d, e, g in product(range(p), repeat=3):
            if d*g*(e*e - d*g) % p == 0:
                continue
            total_triples += 1
            for i in range(p):
                total_good += int(det3([[d,e,f], [e,g,h], [f,h,i]]) % p != 0)
        assert total_triples == (p-1)**3 and total_good == (p-1)**4
        print(f'p={p}: {total_good} open residue quadruples in {p**4}; predicted {(p-1)**4}.')


if __name__ == '__main__':
    run_pencil_checks()
    run_density_checks()
    run_obstruction_check()
