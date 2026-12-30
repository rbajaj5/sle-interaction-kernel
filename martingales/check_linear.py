#!/usr/bin/env python3
"""Algebra and numerical diagnostics for Passage-Linear. No SLE sampling."""
import mpmath as mp
import sympy as sp

from check_constant import rescaled_outer


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def symbolic():
    t, L, A, Ap, c, d, k = sp.symbols("t L A Ap c d k")
    p = 4/k
    h = 2*p - 1
    delta = h + p
    a = 1 - delta
    gamma = sp.Rational(1, 6)

    def check(name, residual):
        require(sp.simplify(residual) == 0, name)
        print(name, "residual = 0")

    check("height exponent", a - 2*(k-6)/k)
    check("real density drift", p*(2-k/2)+k*p**2/2-2*h)
    check("tilted log drift", 2-k/2+k*p-(6-k/2))
    check("stopped angular drift", k*(delta-h)/2-2*delta-2*a)
    # Keep independent symbols for the amplitude and the regular part.
    expa = sp.exp(a.subs(k, 6+t)*L)
    matched = (A+t*Ap)*(expa-1)/t + expa*(c+d*t)
    series = sp.series(matched, t, 0, 2).removeO().expand()
    check("critical value", series.coeff(t, 0)-A*L/3-c)
    check("derivative including free slope",
          series.coeff(t, 1)-A*L**2/18-(Ap/3-A/18+c/3)*L-d)
    Dpsi = sp.symbols("Dpsi")
    log_derivative = (1/k-2*p.diff(k)*Dpsi).subs(k, 6)
    check("beta derivative cancellation", log_derivative/3-sp.Rational(1, 18)
          -2*Dpsi/27)
    # All margins below are affine in k, reciprocal-affine, or monotone.
    for end in (sp.Rational(59, 10), sp.Rational(61, 10)):
        margins = [h-gamma, 4-k/2-k*gamma/2, 2-delta-sp.Rational(2, 3),
                   6-k/2-k/32, 2*delta-(k/2-2)/2-k/8, a+sp.Rational(1, 16)]
        require(all(expr.subs(k, end) > 0 for expr in margins), "drift margins")
        powers = [(1+a)/10, (2-delta)/10, 9*gamma/10-p/10,
                  (sp.Rational(1, 3)-sp.Rational(1, 16))/10,
                  sp.Rational(9, 20)-delta/10]
        worst = min(expr.subs(k, end) for expr in powers)
        require(worst > sp.Rational(1, 40), "matching margins")
        print("k =", end, "minimum decay power =", worst)


def numerics():
    mp.mp.dps = 70
    q = mp.mpf
    I = mp.beta(q(1)/2, q(1)/6)
    c = (8+12*mp.log(3))/I**2
    b0 = -32*(mp.log(2)+mp.pi/mp.sqrt(3))/(9*I**2)
    b = b0+c/3
    leading = 4/(3*I**2)
    # Integrate both I and its k derivative using v=sinh(u).
    weight = lambda u: mp.cosh(u)**(-q(1)/3)
    J = 2*mp.quad(weight, [0, 1, mp.inf])
    Jp = q(4)/9*mp.quad(lambda u: weight(u)*mp.log(mp.cosh(u)),
                        [0, 1, mp.inf])
    Aq = 24/J**2
    Ap = 4/J**2-48*Jp/J**3
    require(abs(Ap/3-Aq/18-b0) < q("1e-60"), "amplitude quadrature")
    # Independent representation from Passage-Constant sections 3 and 9.
    B = q(3)/2*mp.quad(lambda t: t*t/(1+t*t+t**4), [0, 1])
    x = q("1e-22")
    outer = rescaled_outer(x)-mp.log(1/x)/3
    cq = (16*B+24*outer)/J**2
    gap = abs(Ap/3-Aq/18+cq/3-b)
    require(gap < q("1e-21"), "combined quadrature")
    for label, value in [("quadratic log", leading), ("explicit part", b0),
                         ("regular part", c/3), ("single log (signs)", b),
                         ("single log (indicators)", b/4), ("quadrature gap", gap)]:
        print(label, "=", mp.nstr(value, 34))

    def model(t, L, slope):
        k = 6+t
        A = 4*k/mp.beta(q(1)/2, 4/k-q(1)/2)**2
        z = (2-12/k)*L
        return A*mp.expm1(z)/t+mp.exp(z)*(c+slope*t+7*t*t)

    print("Two-height finite differences on a model, not SLE data")
    step = q("1e-20")
    for slope in (-13, 0, 27):
        def residual(L):
            sec = (model(step, L, slope)-model(-step, L, slope))/(2*step)
            return sec-leading*L**2

        estimate = (residual(47)-residual(11))/36
        print("slope =", slope, "extracted b =", mp.nstr(estimate, 30))
        require(abs(estimate-b) < q("1e-28"), "two-height secant")


if __name__ == "__main__":
    symbolic()
    numerics()
    print("All checks passed.")
