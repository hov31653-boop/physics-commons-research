"""Integer certificate for the two-dimensional kernel, 320 <= n < 5000."""
from math import isqrt, factorial
from fractions import Fraction as Q

SCALE = 10**18
ERR = 10**10  # 10^-8 in scaled units


def differences(m):
    # v[(j-1)//2] approximates SCALE*(J_j - J_m), j odd and positive.
    v = [0]*((m+1)//2)
    z = 0
    for j in range(m, 2, -2):
        sign = 1 if j % 8 in (1, 7) else -1
        z = (sign*2*m*m*SCALE + (m-j)*z)//(m+j)
        v[(j-3)//2] = v[(j-1)//2] - z
    return v


def check(n):
    m = 2*n+1
    v = differences(m)
    # All transfer inequalities in units of 1/(SCALE*2000*m^2).
    m2 = m*m
    den = 2000*SCALE*m2
    p = 2000*SCALE*(m2+4*m+9)
    q = 2000*SCALE*(m2+12*m+100)
    def top(l):
        b = 0 if l % 8 == 1 else 1
        return (v[abs(l)//2]-v[b]+ERR)*2000*m2

    # W(t)=polynomial / (1000*m^5).
    wden = 1000*m**5
    def poly(t):
        return ((15-t)*m2*1000+(500*m+10000)*t*t*m
                -1000*t**3*m+1000*t**4)*m2+t**8

    for u in range(1-8*((m+1)//8), m+1, 8):
        if u == 1:
            continue
        loss = p*(u-1)-top(u)
        threshold = SCALE*m*(u-1)**2
        if u*u <= 80*m:
            assert loss >= threshold, (n, u, 'sym')
        else:
            assert loss >= -4000*threshold, (n, u, 'sym tail')
    count = 0
    for l in range(-3-8*((m-3)//8), m+1, 8):
        if l == -3:
            continue
        cost = top(l)+q*(l+3)
        threshold = SCALE*m*(l+3)**2
        if l*l > 76*m:
            assert cost <= 4000*threshold, (n, l, 'alt tail')
            continue
        a = cost+threshold  # h = a/(3*den)
        if a <= 0:
            continue
        u, t = -2-l, 2-l
        assert u*u <= 80*m and abs(t) <= m
        b = p*(u-1)-top(u)-SCALE*m*(u-1)**2
        assert 3*b > a and poly(u)*(3*b-a)*den >= a*b*wden, (n, l, 'sym cost')
        assert poly(t)*3*den >= a*wden, (n, l, 'alt cost')
        count += 1
    # Uniform moment cost versus available linear term.
    bound2 = 2*m + 12*Q(isqrt(n*10**6)+1, 1000) + 23
    assert (Q(1,2)+Q(10,m))*bound2 + 86 < Q(4*q*m,3*den), n
    return count


def constants():
    exp19 = sum(Q(19**i, factorial(i)) for i in range(60))
    assert 4*10000/exp19 < Q(1,4001)
    e = sum(Q(1, factorial(i)) for i in range(10))
    for r, c in [(4,35),(8,5000)]:
        assert 4*(2*r)**(r//2)/e**(r//2) < c
    assert 2*10000**2 + 1 < ERR
    assert SCALE*(2*10000**2 + 16*10000**4) < 2**320
    for m in range(641, 10000, 2):
        assert 9*m+24*(1+Q(3*(m-3)*(m-4), 2*(2*m-11))) < 28*m


def cross_check():
    # Independently integrate the polynomial at alpha=0 by exact fractions.
    for n in (320, 500, 1000):
        m = 2*n+1
        v = differences(m)
        for j in (1, 3, 11, 101, m-2, m):
            a, b = 1, j
            value = Q(0)
            for i in range(1, m-1):
                num = j*b-(m-i+1)*a
                assert num % (i+1) == 0
                a, b = b, num//(i+1)
                if i%2:
                    value += Q((-1)**((i+1)//2)*b, i+1)
            value *= Q(m*m, 2**(n+1))
            if j == 1:
                origin = value
            assert abs((value-origin)*SCALE-(v[j//2]-v[0])) < ERR
    print("Independent polynomial integration at 18 test points passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required.")
    constants()
    cross_check()
    total = 0
    for n in range(320, 5000):
        total += check(n)
    print("All 4680 sizes n=320..4999 passed.")
    print("Positive transfer costs checked:", total)
