#!/usr/bin/env python3
"""Check the critical outer SLE6 integral using SymPy and mpmath.

Run with Python 3, SymPy and mpmath. No external data or network is needed.
The symbolic checks use independent z, zb. Numerics first integrate on the
three original real intervals, then use an independent rescaled integral.
U = I (b(x,i) - 1/2) / (2x), hence the outer limit after subtraction
is D/6 in section 9 of Passage-Constant.tex. The last calculation uses
the integral for the inner term B, separately from the digamma formula.
No test establishes the stopping, conditioning or convergence arguments.
"""

import mpmath as mp
import sympy as sp


def exact_checks():
    z, zb, u, w, wb, x, r = sp.symbols("z zb u w wb x r")

    def check(name, residual):
        reduced = sp.simplify(sp.factor(residual))
        if reduced != 0:
            raise ArithmeticError(f"{name} failed with residual {reduced}")
        print(f"{name} residual = {reduced}")

    # x and both parts w, wb have one common real noise sqrt(6) dB.
    # q is the drift coefficient of x and w and wb have additional drift q-2/x.
    def noise(f):
        return sum(sp.diff(f, t) for t in (x, w, wb))

    def generator(f, q):
        return (3 * noise(noise(f)) + q * noise(f)
                + (2/w-2/x)*sp.diff(f, w) + (2/wb-2/x)*sp.diff(f, wb))

    # Relative drift (section 2), angular generator and density at section 6.
    v, b = sp.symbols("v b", real=True)
    slope = (b-sp.Rational(1, 3))*v/(1+v*v)
    drift = -2*b+4*v*slope+3*(1+v*v)*(slope.diff(v)+slope**2)
    check("relative drift of P_b", drift-3*b*(b-1)-3*(b-sp.Rational(1, 3))*(1-b)/(1+v*v))
    check("logarithmic test at one", drift.diff(b).subs(b, 1)-3+2/(1+v*v))
    # T=tanh U, T' = 1-T^2 and T'' = -2T(1-T^2).
    check("tilted drift of T", 5*v*(1-v*v)-6*v*(1-v*v)+v*(1-v*v))
    # Log of (x_0/X_t)^(1/3) exp(-(2/3) integral dt/X_t^2).
    check("relative drift of boundary density",
          -(2-3)/(3*x*x)-2/(3*x*x)+3/(9*x*x))
    F = sp.Function("F")(x, w, wb)
    check("h-transform L_*(F/x) - (L_Q F)/x",
          generator(F/x, 6/x) - generator(F, 0)/x)
    for W in (w, wb):
        Z = x / (x - W)
        check(f"mapped noise factor for {W}", x * noise(Z) - Z)
        check(f"mapped drift for {W}",
              x**2 * generator(Z, 0) - 2*Z**2/(Z-1))

    # K^3 avoids any fractional-power ambiguity. The ratios K_i/K are
    # the corresponding logarithmic derivatives of K^3 divided by three.
    K3 = ((z-zb)/(2*sp.I) * z*zb*(z-1)*(zb-1)
          / (u*(u-1)*(u-z)*(u-zb))**2)

    def log_derivative(t):
        return sp.factor(sp.diff(K3, t)/(3*K3))

    dz, db, du = (log_derivative(t) for t in (z, zb, u))
    LK_over_K = (
        3*z**2*(sp.diff(dz, z)+dz**2)
        + 6*z*zb*(sp.diff(dz, zb)+dz*db)
        + 3*zb**2*(sp.diff(db, zb)+db**2)
        + 2*z**2/(z-1)*dz + 2*zb**2/(zb-1)*db
    )
    A = -2*u*(u-1)*(z/((z-1)*(u-z)) + zb/((zb-1)*(u-zb)))
    check("(LK - d_u(AK))/K", LK_over_K - sp.diff(A, u) - A*du)
    # A K = O(|u-j|^(1/3)) at j=0,1 and O(|u|^(-5/3)) at infinity.
    for point in (0, 1, sp.oo, -sp.oo):
        check(f"cubic endpoint flux at {point}", sp.limit(A**3*K3, u, point))

    # u=x/(x-r) maps the three intervals r<0, 0<r<x, r>x onto
    # (0,1), (1,infinity), (-infinity,0) preserving orientation.
    U = x/(x-r)
    pullback = K3.subs({z:x/(x-w), zb:x/(x-wb), u:U})*sp.diff(U, r)**3
    proposed = ((w-wb)/(2*sp.I)*w*wb/((x-w)*(x-wb))
                * (1-x/r)**2 / ((r-w)*(r-wb))**2)
    check("cubic real-integral change of variable", pullback - proposed)


def direct_outer(x):
    """Integrate the original three periods using cubic endpoints."""
    a = mp.mpf(2)/3
    z = x/(x-mp.j)
    Z = mp.beta(mp.mpf(1)/2, mp.mpf(1)/6)
    D = (z.imag * abs(z*(z-1))**2)**(mp.mpf(1)/3)
    scales = [mp.mpf(0)]
    scales += [mp.mpf(10)**k for k in range(int(mp.floor(mp.log10(x)/3)), 1)]
    scales.append(mp.inf)
    # The substitutions are u=-t^3, t^3/(1+t^3), 1+t^3 respectively.
    left = mp.quad(lambda t: 3*(1+t**3)**(-a)/abs(t**3+z)**(2*a), scales)
    middle = mp.quad(lambda t: 3*(1+t**3)**a/abs((1-z)*t**3-z)**(2*a), scales)
    right = mp.quad(lambda t: 3*(1+t**3)**(-a)/abs(1+t**3-z)**(2*a),
                    [0, 1, mp.inf])
    between = mp.mpf(1)/3 + D*(2*middle-left-right)/(3*Z)
    return Z*(between-mp.mpf(1)/2)/(2*x)


def rescaled_outer(x):
    """Use the rescaled half-line integral, preserving all finite-x terms."""
    a = mp.mpf(2)/3
    Z = mp.beta(mp.mpf(1)/2, mp.mpf(1)/6)

    # t=v^3 near the integrable singularity at zero.
    def small(v):
        t = v**3
        return 3*(2*(1+t)**a - (1-t)**a - v**2)/(1+x*x*t*t)**a

    # t=exp(s) for t>1. Use expm1/log1p to retain the small difference.
    def large(s):
        h = mp.exp(-s)
        plus = mp.expm1(a*mp.log1p(h))
        minus = mp.expm1(a*mp.log1p(-h))
        return (2*plus-minus)/h/(1+(x/h)**2)**a

    L = mp.log(1/x)
    integral = mp.quad(small, [0, 1]) + mp.quad(large, [0, 1, L, mp.inf])
    prefactor = (1+x*x)**(-a/2)
    return (prefactor*integral + (prefactor-1)*Z/(2*x))/6


def numerical_checks():
    mp.mp.dps = 55
    target = mp.mpf(1)/3 + mp.mpf(3)/4*mp.log(3) - mp.pi*mp.sqrt(3)/12
    print("\nExpected outer finite part =", mp.nstr(target, 30))
    print("x         U(x,i)                    U - log(1/x)/3       "
          "error vs target   quadrature gap")
    last = mp.inf
    for k in (2, 6, 12):
        x = mp.mpf(10)**(-k)
        direct = direct_outer(x)
        transformed = rescaled_outer(x)
        remainder = direct - mp.log(1/x)/3
        error = remainder - target
        gap = abs(direct-transformed)
        print(f"1e-{k:<7} {mp.nstr(direct, 21):<25} "
              f"{mp.nstr(remainder, 18):<21} {mp.nstr(error, 7):<17} "
              f"{mp.nstr(gap, 5)}")
        if gap > mp.mpf("1e-32") or not abs(error) < last:
            raise ArithmeticError("Independent quadratures or convergence check failed")
        last = abs(error)
    if last >= mp.mpf("1e-11"):
        raise ArithmeticError("Finite part outside tolerance")
    # Integrate section 3 after the change of variables r=t^6.
    B = mp.mpf(3)/2 * mp.quad(lambda t: t*t/(1+t*t+t**4), [0, 1])
    I = mp.beta(mp.mpf(1)/2, mp.mpf(1)/6)
    a = mp.mpf(2)/3
    psi = mp.digamma
    cp = a*(1+psi(1)-psi(1-a))
    cm = a*(-1+mp.pi/mp.sin(mp.pi*a)-psi(1)+psi(a))
    D = 2*cp-cm+psi(1)-psi(a)
    expected = (8+12*mp.log(3))/I**2
    if max(abs(4*B-psi(mp.mpf(5)/6)+psi(mp.mpf(1)/2)),
           abs(D-6*target), abs(4*(4*B+D)/I**2-expected)) > mp.mpf("1e-48"):
        raise ArithmeticError("Inner or outer constant mismatch")
    print("Inner occupation B =", mp.nstr(B, 30))
    print("Outer finite part D =", mp.nstr(D, 30))
    print("Centered sign limit =", mp.nstr(expected, 36))
    print("All checks passed.")


if __name__ == "__main__":
    exact_checks()
    numerical_checks()
