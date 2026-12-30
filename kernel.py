"""Rational enclosures of the SLE(8/3) correlation. See proofs.md, sections 1–4."""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from functools import lru_cache

Interval = tuple[Q, Q]
HALF = Q(1, 2)


def unit(x: Q) -> Q:
    x = Q(x)
    if not 0 <= x <= 1:
        raise ValueError("expected a rational number in [0, 1]")
    return x


def elementary(s: Q) -> Interval:
    """The Jensen and superharmonic bounds (2)."""
    s = unit(s)
    return 2 * (1 - s) / (5 * (1 + s)), (1 - s*s) / (1 + 8*s + s*s)


def cube_root(x: Q, bits: int) -> Interval:
    """Dyadic bisection using integer cube comparisons only."""
    x = unit(x)
    if bits < 1:
        raise ValueError("bits must be positive")
    d = 1 << bits
    a, b = 0, d
    target = x.numerator * d**3
    while b - a > 1:
        m = (a + b) // 2
        if m**3 * x.denominator <= target:
            a = m
        else:
            b = m
    if a**3 * x.denominator == target:
        b = a
    elif b**3 * x.denominator == target:
        a = b
    return Q(a, d), Q(b, d)


def series(s: Q, terms: int) -> Interval:
    """Direct positive series with a telescoping tail bound."""
    s = unit(s)
    if terms < 0:
        raise ValueError("terms must be nonnegative")
    if s == 0:
        return Q(1), Q(1)
    u = 1 - s
    remaining = u  # a_(k-1) u^k at the start of iteration k
    total = Q(0)
    for k in range(1, terms + 1):
        term = remaining / (3*k + 2)
        total += term
        remaining = (remaining - term) * u
    return total, total + remaining


@lru_cache(maxsize=16)
def midpoint_defect(bits: int) -> Interval:
    lo, hi = series(HALF, bits)
    return 1 - hi, 1 - lo


def reflected(s: Q, at_complement: Interval, bits: int) -> Interval:
    """Use (5) to enclose G(s) given an enclosure at 1-s, for s <= 1/2."""
    s = unit(s)
    if s > HALF:
        raise ValueError("reflection is for s <= 1/2")
    u = 1 - s
    lo, hi = at_complement
    if not 0 <= lo <= hi <= 1:
        raise ValueError("invalid complementary interval")
    a, b = midpoint_defect(bits)
    c, d = cube_root(4*s*u, bits)
    return (1 - b*d - s*hi) / u, (1 - a*c - s*lo) / u


def bounds(s: Q, bits: int = 90) -> Interval:
    """Enclose G(s) within width 4 * 2^(-bits) for all s in [0,1]."""
    s = unit(s)
    if bits < 1:
        raise ValueError("bits must be positive")
    if s == 0 or s == 1:
        return 1 - s, 1 - s
    if s >= HALF:
        lo, hi = series(s, bits)
    else:
        lo, hi = reflected(s, series(1 - s, bits), bits)
    # Each series has width at most 2^(-bits-1). In (5), u >= 1/2.
    # The errors from the two series and the root sum to at most 4 * 2^-bits.
    left, right = elementary(s)
    lo, hi = max(lo, left), min(hi, right)
    if lo > hi or hi - lo > Q(4, 1 << bits):
        raise ArithmeticError("inconsistent enclosure")
    return lo, hi


def outward(pair: Interval, places: int) -> str:
    """Render a closed interval with decimal endpoints rounded outwards."""
    if places < 1:
        raise ValueError("places must be positive")
    lo, hi = pair
    scale = 10**places

    def fixed(n: int) -> str:
        whole, rest = divmod(n, scale)
        return f"{whole}.{rest:0{places}d}"

    return f"[{fixed((lo * scale)//1)}, {fixed(-((-hi * scale)//1))}]"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("s", type=Q, help="squared pseudohyperbolic distance, e.g. 4/9")
    parser.add_argument("--places", type=int, default=17)
    args = parser.parse_args()
    if not 0 <= args.s <= 1 or args.places < 1:
        parser.error("use 0 <= s <= 1 and a positive number of places")
    print("s =", args.s)
    print("Rational bounds:", outward(elementary(args.s), args.places))
    print("Certified G(s):", outward(bounds(args.s, 4*args.places + 10), args.places))
