"""Check Smith exponents in split and nonsplit quartic power bases."""
from itertools import combinations, permutations, product
from math import gcd


def determinant(rows):
    n = len(rows)
    answer = 0
    for perm in permutations(range(n)):
        inversions = sum(perm[i]>perm[j] for i in range(n) for j in range(i+1,n))
        term = (-1)**inversions
        for i,j in enumerate(perm):
            term *= rows[i][j]
        answer += term
    return answer


def smith(quotient):
    divisors = [1]
    for k in (1,2,3):
        g = 0
        for rows in combinations(range(3),k):
            for cols in combinations(range(3),k):
                g = gcd(g, determinant([[quotient[i][j] for j in cols] for i in rows]))
        if not g:
            return None
        divisors.append(g)
    return [divisors[i+1]//divisors[i] for i in range(3)]


def check_matrix(matrix):
    inv = smith(matrix)
    if inv is None:
        return False
    e,f,g = inv
    assert f%e==0 and g%(e*f)==0
    for c in (2,3,6):
        assert smith([[c*x for x in row] for row in matrix])==[c*i for i in inv]
    return True


def mul(a,b,poly):
    coeff = [0]*7
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            coeff[i+j] += x*y
    for i in range(6,3,-1):
        for j in range(4):
            coeff[i-4+j] -= coeff[i]*poly[j]
    return coeff[:4]


def check_quartic_generators():
    count = 0
    for roots in combinations(range(11),4):
        # Project Z^4 along the primitive diagonal scalar.
        matrix = [[x**i-roots[0]**i for i in (1,2,3)] for x in roots[1:]]
        assert check_matrix(matrix)
        count += 1
    for poly in ((2,0,0,0),(1,1,0,0),(3,-2,-1,0),(0,0,0,0)):
        for coords in product(range(3),repeat=3):
            a=[0]+list(coords)
            square=mul(a,a,poly)
            cube=mul(a,square,poly)
            count+=check_matrix([[a[i],square[i],cube[i]] for i in (1,2,3)])
    print("Power-basis Smith tests, including contents 2, 3, 6:",count)


def check_counts():
    for e in range(12):
        for f in range(e,13):
            for g in range(e+f,26):
                columns = [sum(t>=i for t in (e,f,g)) for i in range(1,g+1)]
                assert sum(max(b*(a-b) for b in range(a+1)) for a in columns)==e+f
                assert 2*(e+f)<=e+f+g
                for content in range(6):
                    j0=e+f+g
                    assert 2*(2*content+e+f)+j0<=2*(3*content+j0-content)
    # In the totally split cubic quotient, use directions [x:y] represented
    # by (0,x,y), so the plane index is proportional to xy(x-y).
    for p in (3,5,7,11,13,17):
        points=[(1,t) for t in range(p)]+[(0,1)]
        assert sum(x*y*(x-y)%p==0 for x,y in points)==3
    print("Conjugate column counts, joint index powers, cubic index lines: passed")


def cubic_factor_types():
    for p in (3,5,7,11,13):
        nonsquare=next(a for a in range(2,p) if pow(a,(p-1)//2,p)==p-1)
        irred=next((c,b,0) for b in range(p) for c in range(p)
                   if all((x**3+b*x+c)%p for x in range(p)))
        for coeff,expected in [((0,-1,0),3),((0,-nonsquare,0),1),(irred,0)]:
            c,b,a=coeff
            zeros=0
            for u,v in [(1,x) for x in range(p)]+[(0,1)]:
                # Discard the scalar coordinate of (u*t+v*t^2)^2.
                w1=-2*u*v*b+v*v*(a*b-c)
                w2=u*u-2*u*v*a+v*v*(a*a-b)
                zeros+=(u*w2-v*w1)%p==0
            assert zeros==expected,(p,coeff,zeros)
    print("Cubic etale index-form directions in all three splitting types: 3, 1, 0")


if __name__=="__main__":
    check_quartic_generators()
    check_counts()
    cubic_factor_types()

