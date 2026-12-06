"""Exact exponent checks for the frequency estimates and the orbit integral."""
from fractions import Fraction as F


def square_sieve():
    gamma = F(4, 9)
    third_prime = F(1, 2)  # t has size z to this power.
    assert 3 * third_prime < 2  # simultaneous vanishing of the minors
    third_terms = (-third_prime, -3 + 4 * third_prime, -2 + 3 * third_prime)
    assert max(third_terms) == -F(1, 2)
    assert F(13, 7) * gamma - F(2, 3) == F(10, 63)
    assert 2 * gamma - 1 == -F(1, 9)
    assert gamma < F(1, 2)  # the tiling side is shorter than each sieve prime

    single_moment = F(7, 2)
    single_z = 11 - 2 * single_moment
    single_p = -4 + single_moment / 2
    assert single_moment < 4 and single_z == 4 and single_p == -F(9, 4)
    assert 9 - single_moment - single_z == F(3, 2)  # content power
    double_z = 4 - third_prime
    assert 9 - double_z - 8 == -F(5, 2)
    terms = (-gamma, 8 * gamma - 4, single_z * gamma + single_p,
             4 * gamma - 3, double_z * gamma - 2, -4 * gamma, F(-1))
    assert terms[0] == terms[1] == terms[4] == max(terms) == -gamma
    assert terms[2] == -F(17, 36)
    # A small fixed constant in t ~ z^(2/3) makes every 3-minor
    # strictly smaller than the product of the two primes.
    refined = F(2, 3)
    assert 3 * refined == 2 and refined < 1
    # Cauchy on N frequencies uses (N/t)^(1/2), with N <= t^9,
    # O(t^8), O_eps(t^(4+eps)) in the three nonzero rank cases.
    masses = [(dimension - 1) / F(2) for dimension in (9, 8, 4)]
    assert masses == [4, F(7, 2), F(3, 2)]
    contributions = [-cost + mass * refined for cost, mass in zip((4, 3, 2), masses)]
    assert contributions == [F(-4, 3), F(-2, 3), F(-1)]
    assert max([-refined] + contributions) == -refined
    refined_z = 4 - refined
    assert 9 - refined_z - 8 == -F(7, 3) < -1
    assert refined_z * gamma - 2 == -F(14, 27) < -gamma
    assert gamma == 4 - 8 * gamma  # diagonal vs generic bottleneck
    assert max(1, F(3, 2), 5, 9 - double_z, 4, 2, 3) - 8 < -1
    return 1 / (3 * (3 - gamma))


def rank_three():
    # Multiply each short-relation term Y^a/P^b by Y^-3 and
    # sum dyadically to P^(1/3). Equality a=3 costs a logarithm.
    moment = max(max(F(0), F(a - 3, 3)) - b
                 for a, b in ((9, 3), (5, 2), (3, 1)))
    assert moment == -1
    bad = F(1, 3) * F(-2, 3) + F(2, 3) * moment
    assert bad == -F(8, 9)
    good = -(4 - 5 * F(1, 2)) / 2
    assert good == -F(3, 4) and F(5, 2) < 4
    assert -8 + 2 == -6 and F(7, 2) > 3 and 7 > 3
    saving = max(good, bad, moment, F(4, 3) - 4)
    relative = 3 + saving
    assert relative == F(9, 4)
    # One level w_p for each integer s <= P^rho costs at most P^rho.
    all_squares = 3 - F(4, 9)
    cross = all_squares - relative
    assert cross == F(11, 36)
    assert 1 / (3 * (relative + cross)) == F(3, 23)
    return 1 / (3 * relative)


def moment_loss(s, d, slack):
    growth = max(F(0), 2 - F(2 * s, 3) + (s - 1) * d + s * slack)
    return d / 2 + (F(3, 4) - d / 2 - growth) / (2 * s)


def character_sieve():
    nu = F(1, 8)
    assert 8 * F(1, 6) == 2 * F(2, 3) == F(4, 3)
    assert 1 - F(4, 3) * (1 - F(1, 6)) == -F(1, 9)
    assert F(2, 3) * 3 * nu / 4 < F(1, 12)
    assert 4 * F(1, 12) == F(1, 3)
    for d in (F(0), 2 * nu):
        for slack in (F(0), F(1, 100)):
            assert moment_loss(3, d, slack) == nu + d / 12 - slack / 2
            assert 2 - d > F(4, 3) + slack
    assert [moment_loss(s, F(0), F(0)) for s in range(2, 10)] == [
        F(1, 48), nu, F(3, 32), F(3, 40), F(1, 16), F(3, 56),
        F(3, 64), F(1, 24)]
    lower = 1 / (2 * (4 - nu))
    q_power = F(1, 6) / lower
    length = 2 - q_power
    assert length == F(17, 24) and 4 - nu == 3 * q_power
    actual = [(F(3, 4) - max(0, 2 - s * length)) / (2 * s)
              for s in (2, 3, 4)]
    assert actual == [F(1, 24), nu, F(3, 32)]
    assert 4 * length > 2  # thereafter the saving is 3/(8s)
    return lower


def upper_field_and_overlap(lower):
    b = F(5, 4)
    powers = (b - F(1, 2), b - 1)
    assert powers == (F(3, 4), F(1, 4))
    assert (-6 * powers[0], -2 - 6 * powers[1]) == (-F(9, 2), -F(7, 2))
    upper = F(1, 6)
    assert b - 2 * b * upper == b - F(1, 6) - (2 * b - 1) * upper == F(5, 6)
    assert (F(3, 2) - F(1, 3)) / (2 * b) == F(7, 15)
    assert F(1, 2) / (2 * b - 1) == F(1, 3)
    assert 3 * (upper - lower) == F(7, 62)
    # At each prime v(s) is 0 or 1, and v(lcm(k^3,s)) >= v(k^2 s).
    for s_val in (0, 1):
        assert max(0, s_val) >= s_val
        assert 3 - 2 >= s_val  # v(k)>=1 suffices for every higher valuation
    assert (-4 * powers[0], -2 - 4 * powers[1]) == (-3, -3)
    assert (1 + 2 * powers[0], 1 + 2 * powers[1]) == (2 * b, 2 * b - 1)
    rho = upper - lower
    assert rho == F(7, 186)
    for residual in range(24):
        for content in range(12):
            total = 3 * content + residual
            assert 2 * content + 2 * (residual // 2) <= 2 * (total // 2)
            assert total % 2 <= content + residual % 2
    cyclic = F(1, 2) + 2 * F(557, 2000)
    assert (cyclic - F(5, 6)) / (2 * cyclic) == F(671, 6342) < lower
    assert (cyclic - 1) / (2 * cyclic - 1) == F(57, 1114) < lower
    bound = F(5, 6) / (1 - 2 * lower)
    assert bound == F(155, 138) < (1 - lower) / (1 - 2 * lower) == F(27, 23)
    return rho, bound


def small_class(lower):
    v = 1 - 2 * lower
    assert v == F(23, 31) and F(5, 6) - lower < F(11, 15)
    assert (F(1, 2) - 6 * F(5, 6), F(1, 2) - 6 * F(11, 15)) == (
        -F(9, 2), -F(39, 10))
    # Constant, linear and quadratic coefficients of the cross product.
    gap = v - F(5, 6)
    constant = F(2, 3) * F(1, 10) - gap / 2
    linear = F(2, 10) - F(2, 3) * v - v / 2 + 2 * gap
    quadratic = -2 * v + 2 * v
    assert (constant, linear, quadratic) == (F(209, 1860), -F(263, 310), 0)
    limit = -constant / linear
    assert limit == F(209, 1578) < F(1, 4)
    assert v * limit < F(1, 10) < lower
    for sigma, u in ((F(33, 250), F(1, 128)),
                     (limit, (F(1, 10) - v * limit) / (F(1, 2) - 2 * limit))):
        assert u > 0
        e0 = F(11, 15) + v * sigma + (F(1, 2) - 2 * sigma) * u
        e1 = v * (1 + sigma) - (F(2, 3) + 2 * sigma) * u
        e2 = F(5, 6) - lower + v * sigma - 2 * sigma * u
        if sigma == limit:
            assert e0 == e1 == F(5, 6) and e2 < e0
        else:
            assert max(e0, e1, e2) < F(5, 6)
    return limit


def small_primes():
    # Express exponents in units of min(1,lambda), which is at most lambda.
    theta = xi = eta = F(1, 1000)
    vartheta = 7 * (theta + 2 * eta)
    assert vartheta / 6 > theta + 2 * eta
    shape_margin = F(1, 2) - 10 * vartheta - 60 * xi
    prime_sum_margin = F(1, 12) - 6 * theta - eta
    assert (shape_margin, prime_sum_margin) == (F(23, 100), F(229, 3000))
    # Mod p^2 there are p^20 lifts in all. Singular and smooth zeros
    # contribute O(p^8 * p^10) and O(p^9 * p^9), respectively.
    assert 8 + 10 - 20 == 9 + 9 - 20 == -2
    return shape_margin, prime_sum_margin


if __name__ == "__main__":
    square, nonsquare, zero = square_sieve(), character_sieve(), rank_three()
    assert nonsquare == F(4, 31) < square == F(3, 23) < zero == F(4, 27)
    rho, field_moment = upper_field_and_overlap(nonsquare)
    print("Nonzero square, nonsquare, rank-three zero:", square, nonsquare, zero)
    print("Squarefree-part and small-class overlap cutoffs:", rho, small_class(nonsquare))
    print("Small-prime margins in units of min(1,lambda):", *small_primes())
    print("Unrestricted upper endpoint:", F(1, 6), "field-moment cutoff:", field_moment)
