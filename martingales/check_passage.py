"""Symbolic checks, rational enclosures and finite independent-block calculations."""
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from math import isqrt
import sympy as S


def symbolic():
    k, v, t, r, d, u, z, b, x = S.symbols("k v t r d u z b x", real=True)
    # t = tanh(U), b = f'/f and u is the exponent of cosh in the generator.
    p, h, delta = 4/k, 8/k-1, 12/k-1
    def zero(expr):
        assert S.factor(expr) == 0, S.factor(expr)
    zero(4*v + k/2*(-2*p*v))  # Schramm drift times 1+v^2 after dividing by F'.
    zero(4*t-k*t/2 - k*h*t/2)
    power = k/2*(u*(1-t**2)+u**2*t**2)+(4-k/2)*u*t**2
    zero(power.subs(u,1-h)-2-(k-6))
    zero(power.subs({k:6,u:S.Rational(2,3)})-2)
    zero(delta-h-p)
    lower = p*delta*t
    zero(p*delta-lower**2-h*t*lower-p*delta*(1-t**2)-p*delta*(1-p*delta-h)*t**2)
    zero(p*delta-b*b-h*t*b+(b+p+h*t)*(b-p)-p*h*(1-t))
    zero(1-p*delta-h-2*(k-6)*(k+4)/k**2)
    logH = -2+k/2*(1-t**2)+(4-k/2+k*b/t)*t**2
    zero(logH.subs({k:6,b:S.Rational(2,3)*t})-(1+2*t*t))
    zero(logH.subs({t:1,b:p*delta})-(8-k)*(k+12)/(2*k))
    zero(power.subs({k:6,u:-1}) - 4*t**2 - (-3+t**2))
    # Truncation drift of V, divided by V and multiplied by y^2(1+v^2)^2.
    zero(-8*d*v*v + k/2*(-2*d*(1+v*v)+4*d*(1+d)*v*v)
         +d*(k+(8-k*(1+2*d))*v*v))
    # 2 times integral over an ordered triangle, integrand 4*2 min(s,t)^2.
    zero(16*S.integrate(S.integrate(x**2,(x,0,z)),(z,0,1))-S.Rational(4,3))
    zero(2*S.integrate(x*(1-x)+x**2*z,(x,0,1))-(1+2*z)/3)
    qvar = d**2-4*d**2/3+4*(1+d**2)/6
    zero(qvar-(2+d**2)/3)
    zero(qvar.subs(d,-2*r/S.sqrt(1-r*r))-2*(1+r*r)/(3*(1-r*r)))
    assert Q(2,3)*(1+Q(1,16))/(1-Q(1,16)) == Q(34,45)
    assert Q(34,45)/4 == Q(17,90)
    # Maximal possible gap on the uncapped part of the one-bit construction.
    zero(S.Rational(1,8)-x+2*x*x-2*(x-S.Rational(1,4))**2)
    print("Symbolic generator, tilt, bracket and measurement checks passed.")


def rational_check(R, n=40):
    # Positive coefficients of G(1-u). Subsequent ratios are less than u.
    u = Q(4*R,(R+1)**2)
    term = u/5
    s = Q()
    for j in range(1,n+1):
        s += term
        term *= u*Q(3*j+1,3*j+5)
    lo, hi = R*s, R*(s+term/(1-u))
    assert hi-lo < Q(1,10**14)
    assert abs(lo-Q(4,5)) < Q(4,R) and abs(hi-Q(4,5)) < Q(4,R)
    scale=10**10
    a,b=(lo*scale)//1, -((-hi*scale)//1)
    def f(i):
        return f"{i//scale}.{i%scale:010d}"
    print(f"{R:9d}  [{f(a)}, {f(b)}]")


def bulk_pair_count(N):
    """Return floor(N**(3/4)) using exact integer roots."""
    return isqrt(isqrt(N**3))


def blocks(n,c):
    # Decimal evaluation, not intervals. Unperturbed independent blocks only.
    with localcontext() as ctx:
        ctx.prec=55
        N, q = 2**n, 3*n
        m = bulk_pair_count(N)
        edge=D(5)/4
        shifted=edge*(-D(c.numerator)*D(n).ln()/(n*c.denominator)).exp()
        pairs=[(m,edge.sqrt()),(1,edge),(n-1,shifted)]
        masses=[(D(N-2*m-2*n),edge**(-q))]
        cv=D(0)
        var=D(0)
        for count,upper in pairs:
            r=upper-1
            a,b=(upper/edge)**q,((2-upper)/edge)**q
            masses.extend([(count,a),(count,b)])
            v=(a-b)**2*(1-r*r)
            cv+=count*v*v*2*(1+r*r)/(3*(1-r*r))
            var+=count*v
        def s(j):
            return sum(count*a**j for count,a in masses)
        R=s(4)/s(2)**2
        clock=cv/var**2
        assert D(0)<R<=D(1)
        if n==1024:
            target={Q(0):0,Q(1,6):D(17)/90,Q(1,3):D(34)/45}
            assert abs(clock-target[c])<D('0.003')
        print(f"{n:4d} {str(c):>4}  {2*R:.8f}  {4*R/3:.8f}  {clock:.8f}")


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    symbolic()
    print("SLE(8/3) exact intervals for R times sign covariance")
    for R in (16,64,256,1024,65536,10**8):
        rational_check(R)
    # At n=33, rounding the exponent first would give only 2**24 pairs.
    assert bulk_pair_count(2**33) == 28_215_801
    print("Numerical independent-block variances")
    print("   n    c   Malliavin    Gaussian Q  sign Q")
    for n in (32,128,1024):
        for c in (Q(0),Q(1,6),Q(1,3)):
            blocks(n,c)
    print("All checks passed.")
