"""Integral, trace-zero node frequencies of all four ranks in both pivot cases."""
from itertools import combinations, product
from math import gcd
from random import Random


def det(a):
    if not a:
        return 1
    return sum((-1)**i * x * det([r[:i]+r[i+1:] for r in a[1:]])
               for i,x in enumerate(a[0]))


def transpose(a):
    return list(map(list,zip(*a)))


def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def minor(a,rows,cols):
    return det([[a[i][j] for j in cols] for i in rows])


def main():
    rng = Random(260612)
    tested = 0
    for p,n,unit in product((5,7,11,17),range(1,5),(False,True)):
        for _ in range(12):
            s,t = (rng.randrange(-2*p,2*p) for _ in range(2))
            u = [[1,0,0,0],[s,1,0,0],[-t,0,1,0],[s*t,t,-s,1]]
            a = [[0]*4 for _ in range(4)]
            a[0][0] = 1 if unit else p
            for j in range(1,n):
                a[j][j] = -p*p*(1+rng.randrange(4))
                if j <= 2:
                    a[0][j] = a[j][0] = p*rng.randrange(1,p)
            h = mul(mul(u,a),transpose(u))
            assert h[0][3]+h[1][2] == 0
            for size, power in ((2,2),(3,4),(4,6)):
                sets = tuple(combinations(range(4),size))
                vals = [minor(h,rows,cols) for rows in sets for cols in sets]
                assert all(v % p**power == 0 for v in vals)
                assert any(vals) == (size <= n)
            if n == 3:
                cofactors = [(-1)**i * minor(h,(0,1,2),tuple(j for j in range(4) if j!=i))
                             for i in range(4)]
                factor = 0
                for x in cofactors:
                    factor = gcd(factor,x)
                assert factor and factor % p**4 == 0
                w = [v//factor for v in cofactors]
                assert all(sum(x*y for x,y in zip(row,w)) == 0 for row in h)
                assert sum(row[0]*v for row,v in zip(u,w)) % p == 0
            tested += 1
    print("rational-rank and node-minor configurations:", tested)


if __name__ == "__main__":
    main()
