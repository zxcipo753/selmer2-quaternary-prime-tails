"""Finite checks for trace slices and the nilpotent-ruling count."""
from itertools import combinations, product


def gram(v,w,p):
    return sum(a*b for a,b in zip(v,reversed(w)))%p


def reduced_planes(p):
    for i,j in combinations(range(4),2):
        nonpivot = set(range(4))-{i,j}
        slots = [(0,k) for k in sorted(nonpivot) if k>i]
        slots += [(1,k) for k in sorted(nonpivot) if k>j]
        for values in product(range(p),repeat=len(slots)):
            rows=[[0]*4 for _ in range(2)]
            rows[0][i]=rows[1][j]=1
            for (r,k),x in zip(slots,values):
                rows[r][k]=x
            yield rows


def trace_counts(p):
    isotropic=0
    distinct=set()
    for u,v in reduced_planes(p):
        a,b,c=gram(u,u,p),gram(u,v,p),gram(v,v,p)
        isotropic += not any((a,b,c))
        for x,y,z in product(range(p),repeat=3):
            if (a*x+2*b*y+c*z)%p:
                continue
            vals=tuple((x*u[i]*u[j]+y*(u[i]*v[j]+v[i]*u[j])+z*v[i]*v[j])%p
                       for i in range(4) for j in range(i,4))
            distinct.add(vals)
    assert isotropic==2*(p+1)
    nplanes=(p*p+1)*(p*p+p+1)
    assert len(distinct)<=(nplanes-isotropic)*p**2+isotropic*p**3
    assert len(distinct) < 4*p**6
    print("p=%d trace-zero rank-at-most-two matrices: %d" % (p,len(distinct)))


def rulings():
    # Standard split determinant pairing on 2 by 2 tensors; signs and
    # a coordinate permutation convert it to the antidiagonal convention.
    for a,b in ((1,0),(2,1),(1,3),(-2,3)):
        u=(a,0,b,0)
        v=(0,a,0,b)
        D=a*a+b*b
        assert sum(x*y for x,y in zip(u,v))==0
        assert sum(x*x for x in u)==sum(x*x for x in v)==D
        for x,y,z in ((3,1,12),(5,0,7),(-6,3,2)):
            n=x*z-y*y
            mat=[[x*u[i]*u[j]+y*(u[i]*v[j]+v[i]*u[j])+z*v[i]*v[j]
                  for j in range(4)] for i in range(4)]
            for p in (3,5,7):
                minors=[mat[i][k]*mat[j][l]-mat[i][l]*mat[j][k]
                        for i,j in combinations(range(4),2) for k,l in combinations(range(4),2)]
                assert all(v%p==0 for v in minors)==(n%p==0)
    print("Ruling bases and binary determinant congruences: passed")


if __name__=="__main__":
    trace_counts(3)
    trace_counts(5)
    rulings()

