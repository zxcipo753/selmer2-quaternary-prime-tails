"""Finite tests of transversality on seven-dimensional determinant slices."""
from itertools import combinations, permutations, product
from math import prod


def det(matrix):
    n=len(matrix)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
               *prod(matrix[i][j] for i,j in enumerate(p)) for p in permutations(range(n)))


def insert_pivot(vector,basis,p):
    row=[x%p for x in vector]
    for i,old in sorted(basis.items()):
        v=row[i]
        row=[(a-v*b)%p for a,b in zip(row,old)]
    i=next((j for j,x in enumerate(row) if x),None)
    if i is not None:
        inv=pow(row[i],-1,p)
        basis[i]=[(x*inv)%p for x in row]


def matrix(x):
    h=[[0]*4 for _ in range(4)]
    for n,(i,j) in enumerate(coords):
        h[i][j]=h[j][i]=x[n]
    h[1][2]=h[2][1]=-h[0][3]
    return h


def restricted_gradients(fixed):
    free=[i for i in range(9) if i not in fixed]
    basis={}
    invertible=False
    for xs in product(range(3),repeat=7):
        x=[0]*9
        for i,u in zip(free,xs):
            x[i]=u
        h=matrix(x)
        if det(h)%3:
            invertible=True
        else:
            adj=[[(-1)**(i+j)*det([[h[k][v] for v in range(4) if v!=j]
                                    for k in range(4) if k!=i]) for j in range(4)] for i in range(4)]
            gradient=[adj[i][j]*(1+(i!=j)) for i,j in coords]
            gradient[coords.index((0,3))]-=2*adj[1][2]
            insert_pivot([gradient[i] for i in free],basis,3)
        if invertible and len(basis)==7:
            break
    assert invertible and len(basis)==7, fixed


if __name__=="__main__":
    coords=[(i,j) for i in range(4) for j in range(i,4) if (i,j)!=(1,2)]
    for pair in combinations(range(9),2):
        restricted_gradients(pair)
    # Three additional cuts can give a repeated factor, just beyond the lemma.
    for a,b,c,d,e,f in product(range(2),repeat=6):
        h=[[0,0,0,a],[0,b,-a,c],[0,-a,d,e],[a,c,e,f]]
        assert det(h)==-a*a*(b*d-a*a)
    print("All 36 coordinate seven-spaces over F_3 have full gradient span.")
    print("The explicit six-space has a repeated determinant factor.")

