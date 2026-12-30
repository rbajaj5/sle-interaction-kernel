#!/usr/bin/env python3
"""Check algebra and finite-x integrals for Passage-Rate.tex, not the SLE proof."""
import mpmath as mp
import sympy as s
from check_constant import direct_outer, rescaled_outer


def zero(name, expr):
    residual = s.factor(s.simplify(expr))
    if residual != 0:
        raise ArithmeticError((name, residual))
    print(name, "residual = 0")


def algebra():
    r = s.Rational
    u, v, b, k, ell, T = s.symbols("u v b k ell T", real=True)
    # At U=X, a=u+iv=1-X/V. Real clock noise coefficients
    # are divided by sqrt(6). Use log delta, log q and log |V/X|.
    j = k + 2*b
    drift = -j - 2*b*(-1+2*u) + b*(2*u-u*u+v*v) - r(2, 3)*(u*u+v*v)
    noise = -j + 2*b - b*u
    poly = 3*k*k-k+(6*k-2)*b*u+(3*b*b-b-r(2, 3))*u*u+(b-r(2, 3))*v*v
    zero("distortion weight", drift+3*noise**2-poly)
    general = poly.subs({b: r(3, 8), k: r(1, 4)})
    if not (general.coeff(v, 2) < 0 and general.coeff(u, 2) < 0
            and s.discriminant(general.subs(v, 0), u) < 0):
        raise ArithmeticError("general approach lacks strict drift")
    circ = poly.subs({b: r(2, 3)-ell, k: r(1, 3)-ell/4}).expand()
    zero("circular weight", circ-ell*(-r(1, 4)+3*ell/16
         + (-1+3*ell/2)*u + (-3+3*ell)*u**2 - v**2))
    zero("separated radii", -r(2, 3)-b*(2*T*T-1)+3*b*b*T*T
         - (b-r(2, 3)+(3*b*b-2*b)*T*T))
    # Angular generator in U; T=tanh U. f=sech(U)^(2/3).
    zero("angular eigenfunction", 3*(-r(2, 3)*(1-T*T)+r(4, 9)*T*T)
         + 5*T*(-r(2, 3)*T)+2)
    zero("angular harmonic sign", 3*(-r(5, 3)*T)+5*T)
    t, U = s.symbols("t U")
    D = s.exp(-2*t)*s.sinh(U)
    op = lambda f: s.diff(f, t) + 3*s.diff(f, U, 2) + 5*s.tanh(U)*s.diff(f, U)
    zero("tilted real coordinate", op(D)-6*D)
    zero("product cross term", op(D*s.Function("m")(U))
         - D*op(s.Function("m")(U))-6*D*s.Function("m")(U)
         - 6*s.exp(-2*t)*s.cosh(U)*s.diff(s.Function("m")(U), U))
    zero("linear cancellation", -r(4, 27)+r(2, 9)*r(2, 3))
    zero("discount root", 3*r(2, 3)*(1+r(2, 3))-r(10, 3))
    zero("power balance", r(7, 3)*r(6, 13)-2*(1-r(6, 13)))
    zero("log balance", 5-r(7, 3)*r(12, 13)-(1+2*r(12, 13)))


def horizontal(x, I):
    """Differentiate the original kernel at w=i, integrating on both sides."""
    a = mp.mpf(2)/3
    A = (1+x*x)**(-a/2)

    def side(v, sign):
        if v == 0:
            return mp.mpf(0)
        return (4*sign*v/3)*(1+v*v)**(-a-1)*(abs(1-sign*x/v)**a-1)/x

    change = mp.quad(lambda v: 2*side(v, -1)-side(v, 1), [0, x, 1, mp.inf])
    full = 6*x*rescaled_outer(x)+I/2
    return A*change + a*full/(1+x*x)


def quadrature():
    mp.mp.dps = 55
    I = mp.beta(mp.mpf(1)/2, mp.mpf(1)/6)
    D = 2+9*mp.log(3)/2-mp.pi*mp.sqrt(3)/2
    print("x       finite-part slope      horizontal derivative")
    for n in (2, 6, 12):
        x = mp.mpf(10)**(-n)
        H = 6*direct_outer(x)
        if abs(H-6*rescaled_outer(x)) > mp.mpf("1e-32"):
            raise ArithmeticError("original and rescaled quadratures disagree")
        slope = (H-2*mp.log(1/x)-D)/x
        du = horizontal(x, I)
        print(f"1e-{n:<4} {mp.nstr(slope, 16):<23}{mp.nstr(du, 16)}")
        if max(abs(slope+4*I/27), abs(du-2*I/9)) > 10*x*mp.log(mp.e/x):
            raise ArithmeticError("sample outside numerical tolerance")
    print("limit  ", mp.nstr(-4*I/27, 16), "    ", mp.nstr(2*I/9, 16))
    ch = 1/mp.quad(lambda u: mp.sech(u)**(mp.mpf(5)/3), [0, mp.inf])
    coeff = 4*ch/(9*I)
    if abs(coeff-8/(27*mp.sqrt(3)*mp.pi)) > mp.mpf("1e-48"):
        raise ArithmeticError("coefficient normalization")
    print("Predicted centered 1/R coefficient =", mp.nstr(coeff, 30))
    print("Algebra and quadrature passed. No stochastic limit is tested.")


if __name__ == "__main__":
    algebra()
    quadrature()
