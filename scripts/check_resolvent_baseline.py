"""Exact baseline exponents for the rectangle and generator estimates. Run with Python 3.8+."""
from fractions import Fraction as F


def log_unit_interval(x, terms=24):
    """Rational lower and upper bounds on log(x), for 1 <= x <= 2."""
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    value = 2 * sum(z**(2*i+1)/(2*i+1) for i in range(terms))
    tail = 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return value, value+tail


def log_bounds(x):
    k = 0
    while x < 1:
        x *= 2
        k -= 1
    while x > 2:
        x /= 2
        k += 1
    a,b = log_unit_interval(x)
    lo,hi = log_unit_interval(F(2))
    return a+min(k*lo,k*hi), b+max(k*lo,k*hi)


def check_torsion_constant():
    # BSTTTZ section 5, equations (2) and (4), using monotonicity of beta in v.
    h0,h1 = F(86602540378,10**11), F(86602540379,10**11)
    assert 4*h0*h0 < 3 < 4*h1*h1
    def beta(v):
        ulo,uhi = log_bounds(1+v)
        vlo,vhi = log_bounds(v)
        return (1+v)*ulo - v*vhi, (1+v)*uhi - v*vlo
    beta0 = beta(1/(2*h1)-F(1,2))[0]
    beta1 = beta(1/(2*h0)-F(1,2))[1]
    lo,hi = log_unit_interval(F(2))
    r0,r1 = beta0/hi, beta1/lo
    assert 0 < r0 < r1 < 1
    c0,c1 = 1/(6*(1-r0)), 1/(6*(1-r1))
    assert F(27843374,10**8) < c0 < c1 < F(27843375,10**8) < F(557,2000)


def check_short_vectors():
    # Y=p^y.  The inequalities are affine, so endpoint tests are exact.
    for y in (F(4, 3), F(3, 2)):
        right = 4 * y - 4
        for term in (1, 6 * y - 7, 4 * (y - 1), y, 0):
            assert term <= right
    assert 4 * F(4, 3) - 4 - 2 == -F(2, 3)
    powers = [1 + F(1, i) for i in range(1, 10)]
    all_sides = sum(powers)
    seven = sum(powers[2:])
    assert all_sides == F(29809, 2520)
    assert seven == all_sides - F(7, 2)
    gamma = 3 / seven
    assert gamma == F(7560, 20989)
    assert 2 / seven < 4 and -8 + 7 / seven < -1
    assert gamma < min(F(1, 2), F(2, 3))
    # Rectangle extremizer in the relaxed side-length calculation.
    lengths = [F(1, 2)] * 2 + [gamma * s for s in powers[2:]]
    assert sum(lengths) == 4 and lengths == sorted(lengths, reverse=True)
    assert max(n / power for n, power in zip(lengths, powers)) == gamma
    return gamma


def check_character_moment():
    nu, slack, moment = F(1, 24), F(1, 1000), 5
    top_q = F(4, 3) + slack
    small_conductor = 2 - 8 * nu
    assert small_conductor == F(5, 3)
    assert 3 * nu + small_conductor / 2 == 1 - nu
    assert 3 * nu < F(1, 3)   # rare bad factors k and g_3
    assert small_conductor > top_q
    # These two functions of the conductor exponent decrease throughout.
    dual_loss = moment * top_q - (moment - 1) * small_conductor
    assert dual_loss == F(1, 200)
    for exponent in (small_conductor, F(2)):
        loss = max(F(0), moment * top_q - (moment - 1) * exponent)
        weight = 1 - exponent / 2
        assert loss <= dual_loss and weight <= F(1, 6)
        assert -F(2, 3) + weight + 2 * moment * nu + loss <= -F(47, 600)
    assert -F(47, 600) < -nu
    return 1 / (2 * (4 - nu))


def field_bound(b):
    """For the dyadic sum h_2(F)^2 << D^b, obtain both (X,P) powers."""
    w = F(2, 3) + F(1, 2)
    assert w == F(7, 6) and 1 - w < 0
    pairs = []
    for shift, arch, content in ((0, 0, 0), (F(1, 2), F(1, 3), -2)):
        power = b - w/2 - shift
        # A positive D power inserts X/(k^6 P^2); a negative one sums to 1.
        positive = max(F(0), power)
        assert power != 0 and content - 6 * positive < -1
        pairs.append((w/2 + arch + positive, -w - 2 * positive))
    return pairs


def threshold(pair):
    x, p = pair
    return (x - F(5, 6)) / -p


def main():
    check_torsion_constant()
    gamma, nonsquare = check_short_vectors(), check_character_moment()
    lower = 1 / (3 * (3 - gamma))
    assert nonsquare == F(12, 95)
    assert lower == F(20989, 166221) < nonsquare < F(1, 7)
    assert F(29809, 238041) < lower
    assert (3-gamma)*lower - F(1, 3) == 0
    assert (4-F(1, 24))*lower - F(1, 2) < 0
    assert F(7, 3)*lower - F(1, 3) < 0 and lower < F(1, 6)
    assert F(3, 2)*F(5, 6) == F(5, 4)  # curve height vs cubic discriminant

    upper = field_bound(F(5, 4))
    assert upper == [(F(5, 4), -F(5, 2)), (F(13, 12), -F(3, 2))]
    assert list(map(threshold, upper)) == [F(1, 6), F(1, 6)]
    c = F(557, 2000)  # conservative rational upper bound on 0.2784...
    pure_field = field_bound(1 + c)
    assert list(map(threshold, pure_field)) == [
        (F(1, 6) + c) / (2 + 2*c), F(557, 3114)]
    cyclic = field_bound(F(1, 2) + 2*c)
    assert list(map(threshold, cyclic)) == [F(671, 6342), F(1, 14)]
    assert max(map(threshold, cyclic)) < lower
    for t in map(threshold, pure_field):
        assert F(1, 6) < t <= F(557, 3114) < F(9, 50)
    target_b = F(5, 6)/(1-2*lower)
    assert target_b == F(277035,248486) and target_b > F(13, 12)
    assert list(map(threshold,field_bound(target_b)))[0] == lower
    assert list(map(threshold,field_bound(target_b)))[1] < lower
    old_target = F(87,625)
    assert (3-gamma)*old_target - F(1,3) > 0
    assert (4-F(1,24))*old_target - F(1,2) > 0
    assert F(7,3)*old_target - F(1,3) == -F(16,1875)
    assert F(1, 6) - lower == F(13429, 332442)
    assert lower - F(29809, 238041) == F(1531880, 1465459743)
    print("Baseline square / nonsquare / rank-three thresholds:", lower, nonsquare, F(1, 7))
    print("Baseline upper / field-only / cyclic thresholds:", F(1, 6), F(557, 3114), F(671, 6342))
    print("Baseline interval width:", F(1, 6)-lower)


if __name__ == "__main__":
    main()
