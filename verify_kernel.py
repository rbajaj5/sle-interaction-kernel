"""Reproducible finite checks. The proofs for the full interval are in proofs.md."""
from fractions import Fraction as Q

from kernel import HALF, bounds, cube_root, elementary, reflected, series


def gauss(s, n):
    """Independent enclosure from the original 2F1 for 1-G(s).

    The omitted hypergeometric coefficients are at most one, so after
    multiplying by s the geometric tail is at most (1-s)^(n+1).
    """
    u = 1 - s
    term = total = Q(1)
    for k in range(1, n+1):
        term *= u * Q(3*k+1, 3*k+2)
        total += term
    return 1 - s*total - u**(n+1), 1 - s*total


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def defect(s):
    lo, hi = bounds(s)
    return 1-hi, 1-lo


def check_grid():
    assert bounds(0) == (1, 1) and bounds(1) == (0, 0)
    previous = Q(1)
    for k in range(1, 64):
        s = Q(k, 64)
        lo, hi = bounds(s)
        left, right = elementary(s)
        assert left < lo <= hi < right and hi < previous
        assert right-left == 3*(1-s)**3/(5*(1+s)*(1+8*s+s*s))
        assert (1-hi)**3 > s and (1-lo)**5 < s
        assert hi-lo <= Q(4, 2**90)
        assert overlap((lo, hi), gauss(s, 256))
        assert overlap((lo, hi), series(s, 150))
        a, b = cube_root(s, 48)
        assert a**3 <= s <= b**3 and b-a <= Q(1, 2**48)
        # Equation (3) as an interval, using A/F = sG / ((1-s)(1-G)).
        def slope(g):
            return (1-2*s*g/((1-s)*(1-g)))/3
        if k > 1:
            assert slope(lo) < prev_slope
        assert Q(1,5) < slope(hi) < slope(lo) < Q(1,3)
        prev_slope = slope(hi)
        previous = lo
    print("63 interior points passed independent series, slope, width and power checks.")


def check_distortion():
    # The strict comparisons are made on unrounded rational endpoints.
    for factor in [Q(1,81), Q(1,4), HALF, Q(3,4), Q(99,100)]:
        floor, ceiling = defect(factor)
        assert ceiling**5 < factor
        last = Q(0)
        for k in range(1, 32):
            s = Q(k, 32)
            a, b = defect(factor*s)
            c, d = defect(s)
            assert (a/d)**3 > factor and last < a/d <= b/c < floor
            last = b/c
    print("155 strict distortion comparisons passed.")


def check_special():
    s = Q(4, 9)
    assert elementary(s) == (Q(2, 13), Q(13, 77))
    lo, hi = bounds(s)
    assert Q("0.16059162357129873") < lo <= hi < Q("0.16059162357129874")
    assert Q("0.03467227149724") < (1+5*lo)/52 <= (1+5*hi)/52 < Q("0.03467227149725")
    for n in [1, 2, 4, 8, 12, 24]:
        s = Q(1, 10**(3*n))
        lo, hi = bounds(s, 240)
        a, b = reflected(s, elementary(1-s), 240)
        assert a <= lo <= hi <= b
        if n >= 8:
            assert Q("1.36892681195944") < (1-hi)*10**n
            assert (1-lo)*10**n < Q("1.36892681195946")
    print("Worked example and six near-coincident cases down to s = 10^-72 passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O so that assertions are enabled.")
    check_grid()
    check_distortion()
    check_special()
