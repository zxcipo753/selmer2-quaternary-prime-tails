"""Exact finite-field Fourier checks. All sums are in Z[zeta]/Phi_p."""
from itertools import product


def ternary_det(a,b,c,d,e,f):
    return a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d)


def determinant(a,b,c,d,e,f,g,h,i,j):
    return (a*ternary_det(e,f,g,h,i,j)
            -b*(b*(h*j-i*i)-f*(c*j-d*i)+g*(c*i-d*h))
            +c*(b*(f*j-g*i)-e*(c*j-d*i)+g*(c*g-d*f))
            -d*(b*(f*i-g*h)-e*(c*i-d*h)+f*(c*g-d*f)))


def check_complete_transform():
    p = 3
    reps = [(0,)*k+(1,)*(4-k) for k in range(5)]
    reps += [(0,)*k+(1,)*(3-k)+(2,) for k in range(4)]
    hist = [[0]*p for _ in reps]
    # A has ones at (1,4),(2,3) and their transposes.
    # Test the trace-hyperplane transform at representatives of several ranks.
    probe = [(0,0,0,0),(1,0,0,0),(1,1,0,0),(1,1,1,1),(1,2,1,2)]
    sliced = [[0]*p for _ in probe]
    for a,b,c,d,e,f,g,h,i,j in product(range(p), repeat=10):
        char = (0,1,-1)[determinant(a,b,c,d,e,f,g,h,i,j)%p]
        if not char:
            continue
        diag = a,e,h,j
        for freq, counts in zip(reps,hist):
            counts[sum(x*y for x,y in zip(freq,diag))%p] += char
        if (d+f)%p == 0:
            for freq, counts in zip(probe,sliced):
                counts[sum(x*y for x,y in zip(freq,diag))%p] += char
    s0 = p*(p**3-p**2)*(p**2+p+1)*p*(p-1)
    s1 = p**2*(p**6-p**5-p**3+p**2)
    rank_value = [s0,s1,p**4-p**5,p**4-p**5,p**4]
    for freq, h in zip(reps,hist):
        assert h[1]==h[2] and h[0]-h[1]==rank_value[sum(x!=0 for x in freq)]
    for freq,h in zip(probe,sliced):
        ranks = []
        for t in range(p):
            # B+tA splits into the two symmetric binary blocks.
            rank = 0
            for x,y in [(freq[0],freq[3]),(freq[1],freq[2])]:
                rank += 2 if (x*y-t*t)%p else int(any((x,y,t)))
            ranks.append(rank)
        assert h[1]==h[2] and (h[0]-h[1])*p == sum(rank_value[r] for r in ranks)
    print("Full and trace-hyperplane transforms over F_3:", len(reps)+len(probe), "frequencies")


def check_large_physical_boxes():
    # Representatives in the section B_14=0 of nonzero scalar multiples
    # of rank-one tensors. Projection from A is injective for odd p.
    for p in (3,5,7):
        reps = set()
        for v in product(range(p), repeat=4):
            first = next((x for x in v if x),0)
            if first != 1:
                continue
            for scale in range(1,p):
                shift = scale*v[0]*v[3]
                key = tuple((scale*v[i]*v[j]-(shift if i+j==3 else 0))%p
                            for i in range(4) for j in range(i,4) if (i,j)!=(0,3))
                reps.add(key)
        assert len(reps)==p**4-1
        print("Projected affine cone over F_%d:" % p, len(reps)+1, "points")


if __name__=="__main__":
    check_complete_transform()
    check_large_physical_boxes()

