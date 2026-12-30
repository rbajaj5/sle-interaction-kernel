#!/usr/bin/env python3
"""Exact checks for Passage-Crossover, sections 3–6. Stopping and limits need analytic proofs."""
import sympy as S

Q = S.Rational
k, b = S.symbols("k b", positive=True)
v = S.Symbol("v", real=True)
p, h, delta = 4/k, 8/k-1, 12/k-1
a = 1-delta
D, E = k*b*(b-delta)/2, k*(b-h)/2-2*b


def zero(expr):
    gap = S.factor(expr)
    assert gap == 0, gap


def generator():
    # Work directly with v = sinh U, drift 4v and variance k(1+v²).
    # The spatial log derivative gives P''/P = q' + q².
    q = ((b-h)*S.log(1+v**2)/2).diff(v)
    drift = -2*b+4*v*q+k*(1+v**2)*(q.diff(v)+q**2)/2
    zero(drift-D-(E-D)/(1+v**2))
    zero(q*(1+v**2)-(b-h)*v)
    zero(drift.subs(b, 1)-(k-6))
    zero(D.subs(b, delta))
    zero(E.subs(b, delta)-2*a)
    # A derivative in b gives P_b log H. At criticality the P_1 drift is zero.
    zero(drift.diff(b).subs({k: 6, b: 1})-(3-2/(1+v**2)))
    L, B = S.symbols("L B", positive=True)
    A = (L**a-1)/(k-6)+4*L**a*B/k
    zero(1+(k-6)*A-L**a*(1+2*a*B))
    zero(S.limit(A, k, 6)-S.log(L)/3-2*B/3)
    # Auxiliary exponents j-delta are positive for 4 < k < 8.
    for j, gap in [(2, 3*(1-p)), (1+h, 1-p), (2+h, 2-p)]:
        zero(j-delta-gap)
    for r in [1, 2]:
        zero((1-h)+(r+h-delta)-(r+a))
    print("Stopped power generator, critical derivative and crossover identities passed.")


def deterministic():
    # For 0 < p < 1, replace (1+x²)^(-p) by its lower bound 1/(1+x²).
    # x=|xi|/eta, w<=eta²<=1. The three terms on the right are nonnegative.
    x, w, y = S.symbols("x w y", positive=True)
    zero(y*x-w+w/(y*(1+x*x)) -
         ((y*y-w)*x/y + w*(1-y)/y + w*x*((x-Q(1, 2))**2+Q(3, 4))/(y*(1+x*x))))
    # With z=sqrt(w), normalized displacement (1-z)/2 <= (1-z²)/2.
    z = S.Symbol("z", nonnegative=True)
    zero((1-z*z)/2-(1-z)/2-z*(1-z)/2)
    # t=tanh U for U>=0. Differentiate the conditional variance comparison.
    t, I = S.symbols("t I", positive=True)
    f = S.Function("f")(t)
    J = (1-t*t)**Q(1, 6)
    g = 1-f*f-12*J/I
    zero((1-t*t)*g.diff(t).subs(f.diff(t), 2*J/(I*(1-t*t)))-4*J*(t-f)/I)
    print("Cutoff inequalities and conditional variance derivative passed.")


def constants():
    # For X=R^(b-1)>=1, (X-1+correction)/D <= max(1,correction)*X/D.
    bounds = []
    rows = [(2, 6, 1, Q(5, 4)), (Q(4, 3), Q(4, 3), Q(1, 3), Q(3, 8)),
            (Q(7, 3), Q(28, 3), Q(4, 3), Q(12, 7))]
    for power, d_ref, e_ref, correction in rows:
        d, e = [expr.subs({k: 6, b: power}) for expr in (D, E)]
        assert 0 <= power-h.subs(k, 6) <= 2 and d > 0 and d >= e
        assert (d, e, (d-e)/(2*power)) == (d_ref, e_ref, correction)
        bounds.append(max(1, correction)/d)
    assert bounds == [Q(5, 24), Q(3, 4), Q(9, 49)]
    loss = bounds[0]+(2*bounds[1]+6*bounds[2])/(2*h.subs(k, 6))
    assert loss == Q(5, 24)+Q(9, 4)+Q(81, 49)
    # Positive fourth derivative on x>=0, then integrate x^j=e^(-2ju)
    # against exp(-u/3). Use only rational lower bounds for the cube root.
    x = S.Symbol("x", nonnegative=True)
    f = (1+x)**(-Q(1, 3))
    assert f.diff(x, 4).is_positive
    cubic = sum(f.diff(x, j).subs(x, 0)/S.factorial(j)/(2*j+Q(1, 3)) for j in range(4))
    root, lo = Q(12599, 10000), Q(7259, 1000)
    assert cubic == Q(134500, 46683) and root**3 < 2 and 2*root*cubic > lo
    tail = 1+4*(3+Q(1, 4))/(6*3)  # maximum at R=3 on [3,infinity)
    assert tail == Q(31, 18) and 24/lo**2 < Q(1, 2)
    assert 24*loss/lo**2 < 3 and 8/lo**2+12*tail/lo < 3
    print("Critical power bounds, I > 7.259 and both error constants < 3 passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    generator()
    deterministic()
    constants()
