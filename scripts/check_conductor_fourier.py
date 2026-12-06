"""Exact finite checks of tenth-moment convolution, square parts and conductor collisions."""
from collections import Counter
from math import gcd, isqrt


def squarefree(n):
    return all(n % (i*i) for i in range(2,isqrt(n)+1))


def fundamental(d):
    return d if d % 4 == 1 else 4*d


def jacobi(a,n):
    assert n > 0 and n % 2
    a %= n
    out = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3,5):
                out = -out
        a,n = n,a
        if a%4 == n%4 == 3:
            out = -out
        a %= n
    return out if n == 1 else 0


def character(delta, n):
    e = 0
    while n % 2 == 0:
        e += 1
        n //= 2
    at_two = 0 if not delta%2 else (1 if delta%8 in (1,7) else -1)
    return at_two**e * jacobi(delta,n)


def split(n):
    e, v, r = 0, 1, 1
    while n%2 == 0:
        e += 1
        n //= 2
    i = 3
    while i*i <= n:
        exponent = 0
        while n%i == 0:
            exponent += 1
            n //= i
        v *= i**(exponent//2)
        r *= i**(exponent%2)
        i += 2
    return e,v,r*n


def main():
    weights = {n:(n*n + 2*n)%3-1 for n in range(1,13)}
    b = Counter({1:1})
    for _ in range(5):
        product = Counter()
        for k,a in b.items():
            for n,w in weights.items():
                if w:
                    product[k*n] += a*w
        b = product
    parts = {n:split(n) for n in b}
    conductors = [fundamental(d) for d in range(-55,56) if d not in (0,1) and squarefree(abs(d))]
    assert {4,-4,8,-8} & set(conductors) == {-4,8,-8}
    assert {-3,12,5,-7,-15} <= set(conductors)
    total = 0
    for disc in conductors:
        primal = sum(w*character(disc,n) for n,w in weights.items())
        grouped = 0
        for n,number in b.items():
            e,v,r = parts[n]
            assert 2**e*v*v*r == n and squarefree(r) and r%2
            value = character(disc,2)**e * int(gcd(v,disc) == 1) * character(disc,r)
            assert value == character(disc,n)
            grouped += number*value
        assert grouped == primal**5
        total += grouped**2
    assert total == sum(sum(w*character(d,n) for n,w in weights.items())**10 for d in conductors)
    print("signed fundamental discriminants:", len(conductors), "tenth moment:", total)


if __name__ == "__main__":
    main()
