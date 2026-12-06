"""Exact finite-field Fourier checks. All sums are in Z[zeta]/Phi_p."""
from itertools import product


def ternary_det(a,b,c,d,e,f):
    return a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d)


def determinant(a,b,c,d,e,f,g,h,i,j):
    return (a*ternary_det(e,f,g,h,i,j)
            -b*(b*(h*j-i*i)-f*(c*j-d*i)+g*(c*i-d*h))
            +c*(b*(f*j-g*i)-e*(c*j-d*i)+g*(c*g-d*f))
            -d*(b*(f*i-g*h)-e*(c*i-d*h)+f*(c*g-d*f)))


def fourier_integer(histogram):
    """Read an integer value using 1 + zeta + ... + zeta^(p-1) = 0."""
    assert len(set(histogram[1:])) == 1
    return histogram[0] - histogram[1]


def check_complete_transform(p, expected):
    squares = {x * x % p for x in range(1, p)}
    character = [0] + [1 if x in squares else -1 for x in range(1, p)]
    nonsquare = next(x for x in range(1, p) if x not in squares)
    # Both isometry types in every positive rank, and the zero matrix.
    reps = [(0,) * (4-r) + (1,) * r for r in range(5)]
    reps += [(0,) * (4-r) + (1,) * (r-1) + (nonsquare,) for r in range(1, 5)]
    hist = [[0] * p for _ in reps]
    probes = [(0,0,0,0), (1,0,0,0), (1,1,0,0), (1,1,1,1),
              (1,nonsquare,1,nonsquare)]
    sliced = [[0] * p for _ in probes]

    # Sum over each diagonal fibre once, then test all the characters.
    # The inner loop visits all p^6 off-diagonal arrays with constant memory.
    for diag in product(range(p), repeat=4):
        a, e, h, j = diag
        whole_sum = slice_sum = 0
        for b, c, d, f, g, i in product(range(p), repeat=6):
            sign = character[determinant(a,b,c,d,e,f,g,h,i,j) % p]
            whole_sum += sign
            if (d + f) % p == 0:
                slice_sum += sign
        for freq, counts in zip(reps, hist):
            counts[sum(x*y for x,y in zip(freq,diag)) % p] += whole_sum
        for freq, counts in zip(probes, sliced):
            counts[sum(x*y for x,y in zip(freq,diag)) % p] += slice_sum

    high = p**4 * (p-1) * (p**3-1)
    values = (high, high, p**4 - p**5, p**4 - p**5, p**4)
    assert values == expected
    for freq, counts in zip(reps, hist):
        assert fourier_integer(counts) == values[sum(x != 0 for x in freq)]
    for freq, counts in zip(probes, sliced):
        pencil_sum = 0
        for t in range(p):
            # B+tA splits into two symmetric binary blocks.
            rank = 0
            for x, y in ((freq[0], freq[3]), (freq[1], freq[2])):
                rank += 2 if (x*y - t*t) % p else int(any((x,y,t)))
            pencil_sum += values[rank]
        assert p * fourier_integer(counts) == pencil_sum
    print("F_%d: ranks 0 through 4:" % p, *values, "(%d pencil averages)" % len(probes))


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
        coords = [(i,j) for i in range(4) for j in range(i,4) if (i,j) != (0,3)]
        probes = [({(i,i): 1 for i in range(rank)}, rank) for rank in range(5)]
        # The (2,3) dual coordinate forces the missing (1,4) entry
        # of H to have the opposite value. This test has rank four.
        probes.extend([({(1,2): 1}, 4), ({(0,1): 1}, 2),
                       ({(0,0): 1, (0,1): 2, (1,1): 1}, 1)])
        for entries, rank in probes:
            a = [entries.get(ij, 0) for ij in coords]
            hist = [1] + [0] * (p-1)  # the zero point of the cone
            for point in reps:
                hist[sum(x*y for x,y in zip(a, point)) % p] += 1
            expected = 0 if rank % 2 else p**(4-rank//2)
            assert abs(fourier_integer(hist)) == expected
        print("Projected cone over F_%d:" % p, len(reps)+1, "points and",
              len(probes), "rank-character probes")


if __name__=="__main__":
    check_complete_transform(3, (4212, 4212, -162, -162, 81))
    check_complete_transform(5, (310000, 310000, -2500, -2500, 625))
    check_large_physical_boxes()

