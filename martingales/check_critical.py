"""Independent local checks for KAPPA6.md. These do not justify stopping or limits."""
from fractions import Fraction
from math import factorial
import sympy as s


def equal(a, b):
    gap = s.simplify(s.trigsimp(a - b))
    if gap != 0:
        raise AssertionError(f"nonzero residual: {gap}")


def diffusion():
    x, t, v = s.symbols("x t v", real=True)
    q = s.Rational
    # In the inner clock, dv = 4v ds + sqrt(6(1+v^2)) d beta.
    drift = 4 * v
    variance = 6 * (1 + v**2)
    slope = (1 + v**2) ** (-q(2, 3))
    equal(drift * slope + variance * slope.diff(v) / 2, 0)
    u = s.asinh(v)
    equal(drift * u.diff(v) + variance * u.diff(v, 2) / 2, v / s.sqrt(1 + v**2))
    equal(variance * u.diff(v)**2, 6)

    # x stands for U and t is the new clock. Work directly with the generator.
    def generator(f, drift_x):
        return f.diff(t) + 3 * f.diff(x, 2) + drift_x * f.diff(x)

    H = s.exp(-2*t) * s.cosh(x)
    J = s.cosh(x) ** (-q(1, 3))
    M = H * J
    equal(generator(M, s.tanh(x)) / M, 0)
    tilted = s.tanh(x) + 6 * M.diff(x) / M
    equal(tilted, 5 * s.tanh(x))
    tilted = 5 * s.tanh(x)
    equal(generator(s.log(H), tilted), 3 - 2/s.cosh(x)**2)
    f = 1/s.cosh(x)
    equal(generator(f, tilted) / f, -3 + s.tanh(x)**2)
    for power in [s.Integer(1), q(1, 2)]:
        equal(generator(H**power, tilted) / H**power,
              power * (1 + 2*s.tanh(x)**2) + 3*power**2*s.tanh(x)**2)
    print("Critical generator, density, drift and occupation identities passed.")


def constants():
    # For x=exp(-y), x^a log(1/x) is y exp(-a y), maximized at y=1/a.
    y = s.Symbol("y", positive=True)
    for a in [s.Integer(1), s.Rational(1, 2)]:
        f = y * s.exp(-a*y)
        equal(f.diff(y)*s.exp(a*y), 1 - a*y)
        equal(f.subs(y, 1/a), 1/(a*s.E))
    # Outer error coefficient 8+4 sqrt(2) <= 14.
    assert (14-8)**2 >= 4**2*2
    # Conditional residual factor 2*2^(5/6) <= 4.
    assert 2**6 * 2**5 <= 4**6
    density = 1 / (Fraction(1, 8) - Fraction(1, 16))
    e_lower = sum(Fraction(1, factorial(i)) for i in range(4))
    assert e_lower == Fraction(8, 3)
    assert 4*(1+density) == 68
    assert 2 + (14*4 + density/3) / e_lower == 25
    print("Logarithmic maxima and the arithmetic of 68 + 25 K^2 passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    diffusion()
    constants()
