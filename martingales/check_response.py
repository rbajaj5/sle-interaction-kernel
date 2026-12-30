#!/usr/bin/env python3
"""Finite perturbations from Passage-Crossover bounds and exact response identities.

No simulation of rare events or numerical differentiation of a bounded
remainder. The PDE estimates and stochastic interchanges require review.
"""
import sympy as sp
from mpmath import iv

Q = sp.Rational


def zero(label, expr):
    gap = sp.factor(sp.simplify(expr))
    if gap != 0:
        raise ArithmeticError((label, gap))
    print(label, "residual = 0")


def exact():
    e, L, k, t, x, y, z = sp.symbols("e L k t x y z", real=True)
    # Interpolation chart at c=0. Only degrees 0 through 3 are needed.
    drift = 2*t/(1+z*t)
    fields = [sp.S.One] + [drift.diff(z, j).subs(z, 0) for j in range(3)]
    mat = sp.Matrix([[g.expand().coeff(t, i) for g in fields] for i in range(4)])
    zero("chart determinant", mat.det()+16)
    P = (x*x+y*y)**Q(1, 3)
    zero("horizontal Hessian", (x*x+y*y)*P.diff(x, 2)/P
         - (Q(2, 3)-Q(8, 9)*x*x/(x*x+y*y)))
    zero("angle power derivative", (8/k-1).diff(k).subs(k, 6)+Q(2, 9))
    zero("tilted drift", 4-k/2+k*(1-(8/k-1))-(3*k/2-4))
    zero("angular eigenfunction", 3*(-Q(2, 3)*(1-t*t)+Q(4, 9)*t*t)
         - Q(10, 3)*t*t+2)
    X = Q(1, 6)  # leading normalized integral of log H
    S = (Q(1, 3)-X)/3
    source = Q(2, 9)*(2*S+X)
    generator = -Q(2, 9)*(Q(1, 3)-X)/6
    zero("source contribution", source-Q(5, 81))
    zero("generator contribution", generator+Q(1, 162))
    coeff = source+generator
    zero("total coefficient / K^2", coeff-Q(1, 18))
    predicted = sp.exp(2*e*L/(6+e)).series(e, 0, 3).removeO().expand().coeff(e, 2)
    zero("crossover comparison", predicted-(-L/18+coeff*L**2))
    for b, c in [(2, -1), (8/k, - (8/k-1)), (1+8/k, -8/k)]:
        zero("level exponent", b-(12/k-1)+c-2*(k-6)/k)


def K2(k):
    p = 4/k
    I = iv.sqrt(iv.pi)*iv.gamma(p-iv.mpf(1)/2)/iv.gamma(p)
    return 4*k/I**2


def band(L, e):
    """Bound R*C at a signed perturbation using (5),(6),(8),(11) of [C]."""
    k = 6+e
    h = 8/k-1
    a = 2*e/k
    delta = 1-a
    Z = iv.exp(a*L)
    F = 1+abs(a)/delta

    def U(b):
        D = k*b*(b-delta)/2
        E = k*(b-h)/2-2*b
        if not (D > 0 and b-h <= 2+iv.mpf('1e-50')):
            raise ArithmeticError("auxiliary power out of range")
        return (F+abs(D-E)/(2*b))/D

    amp = K2(k)
    centre = amp*(Z-1)/e
    loss = amp*Z*(U(2)+(2*U(1+h)+6*U(2+h))/(2*h))
    tail = Z*(2*F+8*U(2)+2*amp/(k*delta))
    return centre-loss, centre+tail


def numeric():
    iv.dps = 60
    target = K2(iv.mpf(6))/18
    print("Sign coefficient", target)
    print("Indicator coefficient", target/4)
    print("log R     |k-6|     lower           upper")
    prev = iv.mpf('1e3')
    for j in (2, 3, 4, 6, 8):
        root = iv.mpf(10)**j
        L = root**2
        e = 1/root**3
        lo_p, hi_p = band(L, e)
        lo_m, hi_m = band(L, -e)
        lo = (lo_p-hi_m)/(2*root)
        hi = (hi_p-lo_m)/(2*root)
        if not (lo < target and target < hi and hi-lo < prev):
            raise ArithmeticError("secant check failed")
        prev = hi-lo
        # Guard a final printed digit and verify rounding direction.
        left = f"{float(lo.a)-1e-12:.12f}"
        right = f"{float(hi.b)+1e-12:.12f}"
        if not (iv.mpf(left) < lo and iv.mpf(right) > hi):
            raise ArithmeticError("outward display rounding failed")
        print(f"1e{2*j:<7}1e-{3*j:<6} {left:>15} {right:>15}")
    print("Finite secant checks passed. The analytic proof is separate.")


if __name__ == "__main__":
    exact()
    numeric()
