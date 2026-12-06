"""Check all monic quartics over F_5, F_7 and F_11 and the adjugate test on pencils."""
from collections import Counter
from itertools import permutations, product
from random import Random


def disc(f):
    a,b,c,d,e = f
    i = 12*a*e - 3*b*d + c*c
    j = 72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3
    n, rem = divmod(4*i**3-j*j, 27)
    assert rem == 0
    return n


def degree_of_gcd(f, p):
    a = list(reversed(f))
    b = [(i*a[i]) % p for i in range(1,len(a))]
    while b:
        while len(a) >= len(b):
            shift = len(a)-len(b)
            q = a[-1]*pow(b[-1],-1,p)
            for i, coeff in enumerate(b):
                a[i+shift] = (a[i+shift]-q*coeff) % p
            while a and a[-1] % p == 0:
                a.pop()
        a,b = b,a
    return len(a)-1


def value(f, r):
    out = 0
    for a in f:
        out = out*r+a
    return out


def lifted_gradient(f, p):
    initial = disc(f)
    result = []
    for i in range(1,5):
        h = list(f)
        h[i] += p
        result.append(((disc(h)-initial)//p) % p)
    return result


def all_quartics(p):
    counts = Counter()
    exact = Counter()
    for tail in product(range(p), repeat=4):
        f = (1,) + tail
        degree = degree_of_gcd(f, p)
        counts[degree] += 1
        initial = disc(f)
        assert (initial % p == 0) == (degree > 0)
        if not degree:
            continue
        grad = lifted_gradient(f,p)
        assert (not any(grad)) == (degree >= 2)
        if degree >= 2:
            # These coefficient strata are strong multiples for every lift.
            assert initial % (p*p) == 0
            continue
        r, = [i for i in range(p) if value(f,i)%p == 0
              and value([4,3*f[1],2*f[2],f[3]],i)%p == 0]
        assert grad[-1] and grad == [grad[-1]*pow(r,k,p)%p for k in (3,2,1,0)]
        for t in range(p):
            lift = list(f)
            lift[1] += p*t
            lift[2] += p*(t+1)
            lift[-1] += p*t*t
            marked = disc(lift) % (p*p) == 0
            assert marked == (value(lift,r+p*(t+2)) % (p*p) == 0)
            if marked and disc(lift) % (p**3) != 0:
                exact["smooth"] += 1
    assert all(counts[i] for i in range(4)) and exact["smooth"]
    return counts


PERMS = [(perm,(-1)**sum(perm[i] > perm[j] for i in range(4) for j in range(i+1,4)))
         for perm in permutations(range(4))]
A = [[int(i+j == 3) for j in range(4)] for i in range(4)]


def pencil(b):
    out = [0]*5
    for perm,sign in PERMS:
        coeffs = [sign]
        for i,j in enumerate(perm):
            new = [0]*(len(coeffs)+1)
            for k,v in enumerate(coeffs):
                new[k] += v*A[i][j]
                new[k+1] += v*b[i][j]
            coeffs = new
        for i,v in enumerate(coeffs):
            out[i] += v
    return out


def rank(b,p):
    m = [[v%p for v in row] for row in b]
    row = 0
    for j in range(4):
        pos = next((i for i in range(row,4) if m[i][j]), None)
        if pos is None:
            continue
        m[row],m[pos] = m[pos],m[row]
        for i in range(row+1,4):
            scale = m[i][j]*pow(m[row][j],-1,p)
            m[i] = [(x-scale*y)%p for x,y in zip(m[i],m[row])]
        row += 1
    return row


def check_pencils(p):
    rng = Random(95+p)
    cases = [[[0,0,0,0],[0,1,2,0],[0,2,1,0],[0,0,0,one]] for one in (0,1)]
    for _ in range(320):
        b = [[0]*4 for _ in range(4)]
        for i in range(4):
            for j in range(i,4):
                b[i][j] = b[j][i] = rng.randrange(p*p)
        cases.append(b)
    seen = Counter()
    for b in cases:
        f = pencil(b)
        degree = degree_of_gcd(f,p)
        if degree < 1:
            continue
        smooth = False
        if degree == 1:
            r, = [i for i in range(p) if value(f,i)%p == 0
                  and value([4,3*f[1],2*f[2],f[3]],i)%p == 0]
            smooth = rank([[r*A[i][j]+b[i][j] for j in range(4)] for i in range(4)],p) == 3
        derivatives = []
        for i in range(4):
            for j in range(i,4):
                h = [row[:] for row in b]
                h[i][j] += p
                if i != j:
                    h[j][i] += p
                derivatives.append(((disc(pencil(h))-disc(f))//p)%p)
        assert any(derivatives) == smooth
        seen[degree,smooth] += 1
    assert seen[1,True] and seen[1,False]


if __name__ == "__main__":
    for prime in (5,7,11):
        print("p =", prime, "gcd-degree counts:", sorted(all_quartics(prime).items()))
        check_pencils(prime)
