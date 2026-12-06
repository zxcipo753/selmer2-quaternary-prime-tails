"""Exact power accounting for the determinant sieve, character mean and upper tail."""
from fractions import Fraction as F


def square_sieve():
    g = F(18, 43)
    assert (2 - F(1, 7)) * g > F(2, 3)
    assert 2 * g < 1 and g < F(1, 2)
    assert 9*F(2,9) == 2
    terms = [-g, 8*g-4, 4*g-F(9,4), 4*g-3, F(34,9)*g-2, -4*g, F(-1)]
    assert max(terms)==-g and terms[4]==-g
    # Single exceptional prime, after spending 7/2 powers of the box radius.
    h = F(7,2)
    assert 11-2*h==4 and 9-h-4==F(3,2) and -4+h/2==-F(9,4)
    # Double exceptions, with a zero-discriminant constraint at a third prime.
    assert 9-F(34,9)==F(47,9)
    assert max(t-8 for t in (1,F(3,2),5,F(47,9),4,2,3)) < -1
    assert 18-10-4==4
    # Five long sides impose the two-coordinate product on fixed levels.
    assert (4-5*F(1,2))/2 == F(3,4) and F(5,2)<4
    return 1 / (3 * (3-g))


def moment_loss(s, d, slack):
    return d/2 + (F(3, 4)-d/2-max(F(0), 2-F(2*s, 3)+(s-1)*d+s*slack))/(2*s)


def character_sieve():
    endpoint = F(1, 8)
    assert F(1, 8)*8 == 1
    assert 8*F(1, 6) == 2*F(2, 3) == F(4, 3)
    assert 1-F(4, 3)*(1-F(1, 6)) == -F(1, 9)
    assert F(2, 3)*3*endpoint/4 < F(1, 12)
    assert 4*F(1, 12) == F(1, 3)
    for d in (F(0), 2*endpoint):
        for slack in (F(0), F(1, 100)):
            assert moment_loss(3,d,slack) == F(1, 8)+d/12-slack/2
            assert 2-d > F(4, 3)+slack
    savings = [moment_loss(s,F(0),F(0)) for s in range(2, 9)]
    assert savings == [F(1,48),F(1,8),F(3,32),F(3,40),F(1,16),F(3,56),F(3,64)]
    assert moment_loss(9,F(0),F(0)) == F(1,24)
    return 1 / (2*(4-endpoint))


def upper_field_and_overlap(lower):
    b = F(5, 4)
    assert b-F(1, 2) == F(3, 4) and b-1 == F(1, 4)
    assert -6*(b-F(1,2)) == -F(9,2) and -2-6*(b-1) == -F(7,2)
    assert b-F(1, 6) == F(13, 12)
    alphas = ((b-F(5,6))/(2*b), (b-1)/(2*b-1))
    assert alphas == (F(1,6), F(1,6))
    assert -F(3,2)+F(1,3) == -F(7,6)
    assert F(7,6)/(2*b) == F(7,15)
    assert F(1,2)/(2*b-1) == F(1,3)
    # Extra squarefree part of m supplies one power of its lower cutoff.
    assert (F(7,6)+1)/(2*b)==F(13,15)
    assert (F(1,2)+1)/(2*b-1)==1
    assert (F(1,6)-lower)/F(13,15)==F(35,806)
    for residual in range(24):
        for content in range(12):
            total = 3*content + residual
            assert 2*content+2*(residual//2) <= 2*(total//2)
            assert total%2 <= content + residual%2
    cyclic = F(1,2)+2*F(557,2000)
    assert (cyclic-F(5,6))/(2*cyclic) == F(671,6342)
    assert (cyclic-1)/(2*cyclic-1) == F(57,1114) < lower
    limit_b = F(5,6)/(1-2*lower)
    assert limit_b == F(155,138)
    assert limit_b-1 == F(17,138)
    assert (limit_b-1)/(2*limit_b-1) < lower
    return limit_b


if __name__ == "__main__":
    square, character = square_sieve(), character_sieve()
    assert character == F(4,31) < square == F(43,333) < F(1,7)
    old = F(20989,166221)
    upper = F(1,6)
    assert upper-character == F(7,186) and 3*(upper-character) == F(7,62)
    assert character > old
    print("square / nonsquare / rank three:", square, character, F(1,7))
    print("lower-end gain:", character-old, "remaining width:", upper-character)
    print("sufficient field-moment exponent strictly below", upper_field_and_overlap(character))

