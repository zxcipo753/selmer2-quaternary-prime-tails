"""Check the two ruling obstructions independently in the physical pencil coordinates."""
from itertools import product
from random import Random


def gram(b,u,v):
    return sum(b[i][j]*u[i]*v[j] for i in range(4) for j in range(4) if u[i] and v[j])


def multiply_quadratics(a,b):
    return tuple(sum(a[i]*b[k-i] for i in range(3) if 0<=k-i<3) for k in range(5))


def restriction(b, u, v):
    first=(gram(b,u[0],u[0]),2*gram(b,u[0],u[1]),gram(b,u[1],u[1]))
    last=(gram(b,v[0],v[0]),2*gram(b,v[0],v[1]),gram(b,v[1],v[1]))
    cross=(gram(b,u[0],v[0]),gram(b,u[0],v[1])+gram(b,u[1],v[0]),gram(b,u[1],v[1]))
    return tuple(a-c for a,c in zip(multiply_quadratics(first,last),multiply_quadratics(cross,cross)))


def rank(m,p):
    a=[[x%p for x in row] for row in m]
    row=0
    for col in range(4):
        pos=next((i for i in range(row,4) if a[i][col]),None)
        if pos is None:
            continue
        a[row],a[pos]=a[pos],a[row]
        inv=pow(a[row][col],-1,p)
        for i in range(row+1,4):
            t=inv*a[i][col]%p
            a[i]=[(x-t*y)%p for x,y in zip(a[i],a[row])]
        row+=1
    return row


def check(p, vectors):
    plus=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
    minus=(0,0,-1,0)
    proj=[(1,x) for x in range(p)]+[(0,1)]
    lines=[(a*c,a*d,-b*c,b*d) for (a,b),(c,d) in product(proj,repeat=2)]
    high=vanishing=0
    for coeff in vectors:
        it=iter(coeff)
        mat=[[0]*4 for _ in range(4)]
        for i in range(4):
            for j in range(i,4):
                if (i,j)!=(0,3):
                    mat[i][j]=mat[j][i]=next(it)
        def zero(q):
            return all(x%p==0 for x in q)
        q1=restriction(mat,(plus[0],minus),(plus[1],plus[3]))
        q2=restriction(mat,(plus[0],plus[1]),(minus,plus[3]))
        vanishes=zero(q1) or zero(q2)
        vanishing+=vanishes
        eigens=0
        for v in lines:
            image=[sum(x*y for x,y in zip(row,v))%p for row in reversed(mat)]
            i=next(i for i,c in enumerate(v) if c%p)
            eigens+=all((a*v[i]-image[i]*c)%p==0 for a,c in zip(image,v))
        if eigens>8:
            high+=1
            assert vanishes
        if vanishes:
            rank_one=nilpotent=False
            for r in range(p):
                n=[[x-r*(i+j==3) for j,x in enumerate(row)] for i,row in enumerate(mat)]
                k=rank(n,p)
                rank_one |= k<=1
                nilpotent |= (k==2 and all(
                    sum(n[i][t]*n[3-t][j] for t in range(4))%p==0
                    for i in range(4) for j in range(4)))
            assert rank_one or nilpotent
    return high,vanishing


if __name__=="__main__":
    rng=Random(2606)
    # Test every class modulo 3. At larger primes add rationally
    # degenerate pencils explicitly as well as a reproducible sample.
    for p in (3,7,11):
        if p==3:
            vectors=product(range(p),repeat=9)
        else:
            vectors=[tuple(rng.randrange(p) for _ in range(9)) for _ in range(80)]
            for v in product(range(3),repeat=4):
                r=v[0]*v[3]
                vectors.append(tuple((v[i]*v[j]-r*(i+j==3))%p for i in range(4)
                                     for j in range(i,4) if (i,j)!=(0,3)))
            for x,y,z in [(1,0,1),(1,1,3),(2,3,2)]:
                vectors.append((x,y,0,z,0,0,0,0,0))
        high,zero=check(p,vectors)
        assert zero>0 and high>0
        print("p=%d: %d pencils with more than eight eigenlines, %d vanishing ruling tests"%(p,high,zero))

