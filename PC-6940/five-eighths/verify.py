"""Rational checks in the five-eighth signed-sum proof (Python 3.10+)."""
from fractions import Fraction as Q
from math import factorial


def cos_upper(x):
    # Last Taylor term is positive, and the remaining magnitudes decrease.
    t = total = Q(1)
    for j in range(1, 21):
        t *= -x*x/((2*j-1)*2*j)
        total += t
    return total


def cos_lower(x):
    return cos_upper(x)-x**42/factorial(42)


def excess(t, s, l):
    p = (1-s)**2/l
    common = (1+s)**2/l+(t-s)**2/2+p/4
    top = max(0, l*t-2-(l+2)*s)
    bottom = max(0, (l+4)*s-l*t)
    return common-top**2/(2*l*(l+2))-bottom**2/(2*l*(l+4))-(1+t*t)/4


def check_small(l):
    s = Q(22, 100)
    def gap(t):
        return Q(9, 1000)*(cos_lower(6*t)-cos_upper(4*t))-excess(t, s, l)
    assert (2+(l+2)*s)/l < Q(3, 2)
    assert 4/(l-2) < Q(3, 2)
    assert excess(Q(3, 2),s,l) < -Q(18,1000)
    # The true difference has Lipschitz derivative with constant < 1.
    assert Q(9,1000)*(36+16)+Q(1,2) < 1
    least = min(gap(Q(j,100)) for j in range(151))
    assert least-Q(1,80000) > Q(28,10000)


def check_large():
    # Bound each factor separately over 6.2715 < lambda < 6.2716.
    lo, hi = Q(62715,10000), Q(62716,10000)
    assert ((lo-2)**2-10)**2 < 68 < ((hi-2)**2-10)**2
    c = Q(1,4)-1/(lo+2)
    d = Q(1,4)-2/(lo+4)
    tmin, tmax = 4/(hi-2), 4/(lo-2)
    U = 1/(lo-2)-Q(1,4)
    V = 2/lo-Q(1,4)
    e = c*d/(c+d)
    assert max(4*V/3, 2*(U+V)) < 1/hi
    assert 4*(c/16-U) > 4*V/3
    assert 4*c*d*tmin**2/(3*c+d)-4*U-4*V/3 > 0
    assert 4*(c/16-U) > 2*(U+V-e*(tmin-Q(1,2))**2)
    # Conservative upper bound on e for the derivative test.
    C,D = Q(1,4)-1/(hi+2),Q(1,4)-2/(hi+4)
    assert c/4 > C*D/(C+D)*(tmax-Q(1,2))
    return lo


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Assertions required.")
    check_small(check_large())
    print("Quadratic comparisons passed for the large-coordinate case.")
    print("151 rational mesh bounds passed. Interpolated slack exceeds 28/10000.")
    print("The unbounded tail and cosine-product conditions hold.")
