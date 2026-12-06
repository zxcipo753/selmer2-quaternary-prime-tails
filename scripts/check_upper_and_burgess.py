"""Finite witnesses and exact exponent arithmetic for the rectangle thin-set, dual Burgess, and upper-end estimates.

Uses only the Python standard library. The optional --find-witness searches
the same local coordinate chart used by the deterministically checked example.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
import random
import sys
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


def invariants(f):
    a, b, c, d, e = f
    return (12*a*e - 3*b*d + c*c,
            72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3)


def transpose(matrix):
    return list(zip(*matrix))


def multiply(left, right):
    return [[sum(a*b for a, b in zip(row, column)) for column in transpose(right)]
            for row in left]


def det4(matrix):
    return sum((-1)**j * value * det3([row[:j]+row[j+1:] for row in matrix[1:]])
               for j, value in enumerate(matrix[0]))


def check_exponents():
    harmonic = sum(F(1, i) for i in range(1, 10))
    gamma = 4 / (9 + harmonic)
    nu = F(1, 136)
    critical = 1 / (3 * (3 - gamma))
    nonsquare = 1 / (2 * (4 - nu))
    target = F(87, 625)
    assert gamma == F(10080, 29809)
    assert critical == F(29809, 238041) and critical - F(1, 8) == F(431, 1904328)
    assert F(1, 8) < critical < nonsquare == F(68, 543) < target < F(1, 7)
    burgess = F(23, 256) * (2 - 8 * nu) - (F(4, 3) + F(1, 1000)) / 8
    assert burgess - nu == F(421, 1632000)
    assert F(7, 3) * target - F(1, 3) == -F(16, 1875)
    assert (3 - gamma) * target - F(1, 3) == F(2078942, 55891875)
    assert (4 - nu) * target - F(1, 2) == F(4741, 85000)
    assert target - F(5, 36) == F(7, 22500)
    assert 3 * target - F(5, 12) == F(7, 7500)
    assert 3 - 1 / (3 * target) == F(158, 261)
    assert F(1, 2) - F(1, 10)/F(2, 3) == F(7, 20)
    for a in range(1, 4):
        assert all(b*(a-b) <= F(2*a, 3) for b in range(a+1))
    sides = [gamma * (1 + F(1, i)) for i in range(1, 10)]
    assert sum(sides) == 4
    assert all(x * F(i, i+1) == gamma for i, x in enumerate(sides, 1))
    print("Rectangle and Burgess baseline endpoints:", critical, nonsquare, F(1, 7), F(7, 20))


def chart_vectors(s, t):
    values = (1, s, -t, s*t, s*s, s*s*t, t*t, -s*t*t, s*s*t*t)
    ds = (0, 1, 0, t, 2*s, 2*s*t, 0, -t*t, 2*s*t*t)
    dt = (0, 0, -1, s, 0, s*s, 2*t, -2*s*t, 2*s*s*t)
    return values, ds, dt


def relation_matrix(b):
    return [[2*b[0], b[1], b[2], 0],
            [b[1], 2*b[4], -b[3], b[5]],
            [b[2], -b[3], 2*b[6], b[7]],
            [0, b[5], b[7], 2*b[8]]]


def frequency_matrix(v):
    return [[v[0], v[1], v[2], v[3]],
            [v[1], v[4], -v[3], v[5]],
            [v[2], -v[3], v[6], v[7]],
            [v[3], v[5], v[7], v[8]]]


def relation_shell(p, s, t, radius):
    """All nonzero relations in the closed sup ball. Join in 3 residues."""
    moduli = (p*p, p, p)
    columns = list(zip(*chart_vectors(s, t)))
    domain = range(-radius, radius + 1)

    def partials(group):
        for coeffs in product(domain, repeat=len(group)):
            residue = tuple(sum(x * col[i] for x, col in zip(coeffs, group)) % m
                            for i, m in enumerate(moduli))
            yield residue, coeffs

    left = {}
    for residue, coeffs in partials(columns[:4]):
        left.setdefault(residue, []).append(coeffs)
    for residue, suffix in partials(columns[4:]):
        target = tuple(-x % m for x, m in zip(residue, moduli))
        for prefix in left.get(target, ()):
            b = prefix + suffix
            if any(b):
                yield b


def in_square(v):
    return v >= 0 and isqrt(v) ** 2 == v


def unit_frequency(p, s, t, min_root=1):
    """Search normalized unit pivots in the true compact cutoff, with parity."""
    modulus = p*p
    limit = modulus // 8
    for i, j in product(range(p), repeat=2):
        z = chart_vectors(s+p*i, t+p*j)[0]
        z = tuple(c % modulus for c in z)
        for pivot in range(2, limit + 1, 2):
            if pivot % p == 0:
                continue
            numbers = [pivot]
            for index, c in enumerate(z[1:], 1):
                val = pivot * c % modulus
                if val > limit:
                    val -= modulus
                if abs(val) > limit or (index in (4, 6, 8) and val % 2):
                    break
                numbers.append(val)
            if len(numbers) != 9:
                continue
            h = frequency_matrix(numbers)
            d = det4(h)
            if d >= p**6 * min_root**2 and d % p**6 == 0 and in_square(d // p**6):
                return i, j, tuple(numbers), isqrt(d // p**6)
    return None


def find_witness():
    rng = random.Random(20261206)
    for p in (47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97):
        for _ in range(90):
            s, t = rng.sample(range(2, p - 1), 2)
            for radius in (1, 2):
                relations = list(relation_shell(p, s, t, radius))
                if relations:
                    break
            if not relations or any(in_square(det4(relation_matrix(b))) for b in relations):
                continue
            found = unit_frequency(p, s, t, min_root=2)
            if found:
                print("witness", p, s, t, radius, relations, found, flush=True)
                return
    print("No witness on this finite search.")


def adjugate4(h):
    return [[(-1)**(i+j) * det3([[h[r][c] for c in range(4) if c != i]
                                  for r in range(4) if r != j])
             for j in range(4)] for i in range(4)]


def check_frequency_witnesses():
    data = [
        (47, 40, 6, 29, (276, -5, -105, -218, -200, 116, 160, 227, -244),
         (1, 1, 0, 0, 0, 1, -1, -1, 0), 1, 5),
        (61, 42, 54, 41, (80, -361, 255, 453, -278, 421, -350, -184, 286),
         (1, 2, 2, 0, 1, 2, 1, 2, 1), 2, -48),
    ]
    for p, s, t, lift, values, b, root, det_relation in data:
        h = frequency_matrix(values)
        w = (1, s, -(t+p*lift), s*(t+p*lift))
        for i, j in product(range(4), repeat=2):
            assert abs(h[i][j]) <= p*p//8
            assert (h[i][j]-values[0]*w[i]*w[j]) % (p*p) == 0
        assert sum(h[i][3-i] for i in range(4)) == 0
        assert all(h[i][i] % 2 == 0 for i in range(4))
        assert det4(h) == p**6 * root**2
        assert det4(relation_matrix(b)) == det_relation and not in_square(det_relation)
        signed = {b, tuple(-v for v in b)}
        assert set(relation_shell(p, s, t, max(map(abs, b)))) == signed
        length_squared = sum(x*x for x in b)
        close = {v for v in relation_shell(p, s, t, isqrt(length_squared))
                 if sum(x*x for x in v) <= length_squared}
        assert close == signed
        adj = adjugate4(h)
        assert all(x % p**4 == 0 for row in adj for x in row)
        dual = [[x//p**4 for x in row] for row in adj]
        assert det4(dual) == p*p * root**6
        assert adjugate4(dual) == [[root**4*x for x in row] for row in h]
        basis = [[int(i == j) for j in range(4)] for i in range(4)]
        basis[0] = [p] + [-v for v in w[1:]]
        pullback = multiply(multiply(list(zip(*basis)), h), basis)
        assert all(x % p**2 == 0 for row in pullback for x in row)
        assert det4([[x//p**2 for x in row] for row in pullback]) == root**2
    print("Two true node frequencies and complete shortest-relation balls verified.")


def check_large_roots():
    for p, x, y in [(10009, 100, 3), (65537, 256, 1)]:
        assert all(p % r for r in range(2, isqrt(p)+1)) and x*x+y*y == p
        k = 2*(isqrt(p)//32)
        h = [[p*k*v for v in row] for row in
             [[x, y, 0, 0], [y, -x, 0, 0], [0, 0, -x, y], [0, 0, y, x]]]
        u, z = (x, y, x, -y), (x, y, -x, y)
        assert all((2*x*(h[i][j]//p)-k*(u[i]*z[j]+z[i]*u[j])) % p == 0
                   for i, j in product(range(4), repeat=2))
        assert sum(u[i]*z[3-i] for i in range(4)) % p == 0
        assert sum(u[i]*u[3-i] for i in range(4)) % p == 0
        assert max(abs(v) for row in h for v in row) <= p*p//8
        assert det4(h) == p**6*k**4
    print("Large-square family checked at two primes, with roots 36 and 256.")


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


def check_dual_gauss():

    def rem(dividend, divisor):
        out = list(dividend)
        while out and out[-1] == 0:
            out.pop()
        while len(out) >= len(divisor):
            offset, c = len(out)-len(divisor), out[-1]
            for j, v in enumerate(divisor):
                out[j+offset] -= c*v
            while out and out[-1] == 0:
                out.pop()
        return out

    def divide(dividend, divisor):
        out = list(dividend)
        quotient = [0]*(len(out)-len(divisor)+1)
        for i in range(len(quotient)-1, -1, -1):
            quotient[i] = c = out[i+len(divisor)-1]
            for j, v in enumerate(divisor):
                out[i+j] -= c*v
        assert not any(out)
        return quotient

    cyclotomic = {}
    def phi(n):
        if n not in cyclotomic:
            poly = [-1]+[0]*(n-1)+[1]
            for d in range(1, n):
                if n % d == 0:
                    poly = divide(poly, phi(d))
            cyclotomic[n] = poly
        return cyclotomic[n]

    count = 0
    for d0 in (-30, -15, -7, -6, -3, -2, -1, 2, 3, 5, 6, 15, 30):
        discriminant = d0 if d0 % 4 == 1 else 4*d0
        f = abs(discriminant)
        def char(n):
            if gcd(n, f) != 1:
                return 0
            sign = 1
            while n % 2 == 0:
                sign *= 1 if discriminant % 8 in (1, 7) else -1
                n //= 2
            return sign*jacobi(discriminant, n)
        table = [char(n) for n in range(f)]
        for a in range(f):
            identity = [-char(a)*v for v in table]
            for n, v in enumerate(table):
                identity[n*a % f] += v
            assert not rem(identity, phi(f))
            count += 1
    print("Exact primitive Gauss-transform identities:", count)


def check_orders():
    """Test integrality of the nonmonic order operators via a-special matrices."""
    rng = random.Random(149)
    count = 0
    for a in (-45, -8, 5, 12, 35):
        for _ in range(30):
            w = [rng.randrange(-8, 9) for _ in range(4)]
            bmat = [[0] * 4 for _ in range(4)]
            for i in range(4):
                for j in range(i, 4):
                    bmat[i][j] = bmat[j][i] = w[i]*w[j] + a*rng.randrange(-4, 5)
            tmat = [[-x for x in row] for row in multiply(A, bmat)]
            t2 = multiply(tmat, tmat)
            t3 = multiply(t2, tmat)
            leading, b, ac, ad2, ae3 = pencil_coefficients(A, bmat)
            assert leading == 1 and ac % a == ad2 % a**2 == ae3 % a**3 == 0
            for i, j in product(range(4), repeat=2):
                assert (t2[i][j] + b*tmat[i][j]) % a == 0
                assert (t3[i][j] + b*t2[i][j] + ac*tmat[i][j]) % a**2 == 0
            g = [a, b, ac//a, ad2//a**2, ae3//a**3]
            ig, jg = invariants(g)
            im, jm = invariants([1, b, ac, ad2, ae3])
            assert (im, jm) == (a*a*ig, a**3*jg)
            count += 1
    print("Integral quartic-order actions and invariant scalings:", count)


def check_local_types():
    for p in (5, 7, 11, 13, 17, 19, 23):
        for u in (1, next(i for i in range(2, p) if pow(i, (p-1)//2, p) == p-1)):
            # O/pO = F_p[t]/(t^2-u).  Its unit images of the scalar line
            # are exactly the lines that saturate the product/field.
            images = set()
            for a, b in product(range(p), repeat=2):
                if (a*a-u*b*b) % p:
                    images.add(("slope", b*pow(a, p-2, p) % p) if a else ("infty",))
            assert len(images) == (p-1 if u == 1 else p+1)
    print("Unit orbits on saturated lines checked for 14 local algebras.")


if __name__ == "__main__":
    if "--find-witness" in sys.argv:
        find_witness()
    else:
        check_exponents()
        check_frequency_witnesses()
        check_large_roots()
        check_dual_gauss()
        check_orders()
        check_local_types()
