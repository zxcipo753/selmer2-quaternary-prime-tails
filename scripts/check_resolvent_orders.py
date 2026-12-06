"""Cubic resolvent identities and all local étale splitting types. Standard library."""
from itertools import product
from random import Random


def cubic_disc(a, b, c):
    """Discriminant of x^3+a*x^2+b*x+c."""
    return a*a*b*b - 4*b**3 - 4*a**3*c - 27*c*c + 18*a*b*c


def check_resolvents():
    cases = 0
    for a,b,c,d,e in product(range(-3, 4), repeat=5):
        if a == 0:
            continue
        i = c*c - 3*b*d + 12*a*e
        j = 72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3
        b1 = b*d - 4*a*e
        c1 = 4*a*c*e - a*d*d - b*b*e
        assert 27*cubic_disc(-c, b1, c1) == 4*i**3 - j*j
        assert 9*b1 - 3*c*c == -3*i
        assert 27*c1 + 9*c*b1 - 2*c**3 == j
        cases += 1
    return cases


def multiply(x, y, polynomial, prime=None):
    """Multiply two power-basis vectors modulo a monic polynomial, low terms first."""
    n = len(polynomial)
    out = [0] * (2*n-1)
    for i, xi in enumerate(x):
        for j, yj in enumerate(y):
            out[i+j] += xi*yj
    for degree in range(2*n-2, n-1, -1):
        for j, coefficient in enumerate(polynomial):
            out[degree-n+j] -= out[degree]*coefficient
    return [v % prime if prime else v for v in out[:n]]


def check_indices():
    rng = Random(20261206)
    for _ in range(450):
        poly = [rng.randrange(-9, 10) for _ in range(3)]
        x = [rng.randrange(-7, 8) for _ in range(3)]
        def index(vec):
            square = multiply(vec, vec, poly)
            return abs(vec[1]*square[2] - vec[2]*square[1])
        for k in (1, 2, 3, 5, 12):
            y = [k*v for v in x]
            y[0] += rng.randrange(-30, 31)
            assert index(y) == k**3 * index(x)


def irreducible_polynomial(n, p):
    if n == 1:
        return [0]
    for coeffs in product(range(p), repeat=n):
        if not coeffs[0]:
            continue
        for deg in range(1, n//2+1):
            reducible = False
            for divisor in product(range(p), repeat=deg):
                temp = list(coeffs) + [1]
                for m in range(n, deg-1, -1):
                    for i in range(deg):
                        temp[m-deg+i] -= temp[m]*divisor[i]
                if all(v % p == 0 for v in temp[:deg]):
                    reducible = True
                    break
            if reducible:
                break
        else:
            return list(coeffs)
    raise AssertionError("missing irreducible polynomial")


def local_count(shape, p):
    polynomials = [irreducible_polynomial(n, p) for n in shape]
    block_starts = [sum(shape[:j]) for j in range(len(shape))]
    def ring_product(x, y):
        result = []
        for i, n, poly in zip(block_starts, shape, polynomials):
            result.extend(multiply(x[i:i+n], y[i:i+n], poly, p))
        return result

    answer = 0
    for pivot in range(4):
        for tail in product(range(p), repeat=3-pivot):
            normal = (0,)*pivot + (1,) + tail
            if sum(normal[i] for i in block_starts) % p:
                continue
            basis = []
            for i in range(4):
                if i != pivot:
                    v = [0]*4
                    v[i], v[pivot] = 1, -normal[i]
                    basis.append(v)
            if all(sum(x*y for x,y in zip(normal, ring_product(v,w))) % p == 0
                   for i,v in enumerate(basis) for w in basis[i:]):
                answer += 1
    return answer


def main():
    print("quartics, including imprimitive and zero-discriminant tests:", check_resolvents())
    check_indices()
    # Frobenius-stable unordered pairs give the five theoretical counts.
    expected = {(1,1,1,1):6, (2,1,1):2, (2,2):2, (3,1):0, (4,):0}
    for p in (2, 3, 5, 7):
        actual = {shape:local_count(shape,p) for shape in expected}
        assert actual == expected
        print("étale subalgebras at", p, list(actual.values()))


if __name__ == "__main__":
    main()
