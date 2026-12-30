"""Certified by exact series estimates in the note, not by Lean.
Uses only rational arithmetic, with outward rounding for the displayed interval.
"""
from fractions import Fraction as F
import argparse


def bounds(sigma, terms):
    if not 0 <= sigma <= 1 or terms < 0:
        raise ValueError("sigma outside [0,1] or negative truncation length")
    if sigma == 0:
        return F(1), F(1)
    u = 1 - sigma
    power = a = F(1)
    total = F(0)
    for k in range(1, terms + 1):
        power *= u
        step = a / (3*k+2)
        total += step * power
        a -= step
    return total, total + a * power * u


def interval(pair, places=14):
    lo, hi = pair
    base = 10**places
    def fixed(n):
        return f"{n//base}.{n%base:0{places}d}"
    return "[" + fixed(int(lo*base)) + ", " + fixed(-((-hi*base)//1)) + "]"


def cross(u, v, r, s):
    if min(u, v, r, s) <= 0:
        raise ValueError("both points must be interior")
    return F((u*s-r*v)**2, (u*s+r*v)**2)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Correlation of two passage events on one SLE(8/3) trace.")
    ap.add_argument("points", type=int, nargs=4, metavar=("U","V","R","S"))
    ap.add_argument("--terms", type=int, default=50)
    args = ap.parse_args()
    sigma = cross(*args.points)
    a, b = bounds(sigma, args.terms)
    print("sigma =", sigma)
    print("correlation lies in", interval((a,b)))
    print("exact bound on truncation error =", b-a)
