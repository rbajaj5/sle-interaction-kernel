"""Exact rational and outward-rounded checks. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import comb
from itertools import product
from correlation import bounds, interval

def mu(x):
    return x*x/(1+x*x)

def sd(x):
    return x/(1+x*x)

def sigma(x,y):
    return ((x-y)/(x+y))**2

def joint(x,y,terms=70):
    p,q=mu(x),mu(y)
    lo,hi=bounds(sigma(x,y),terms)
    a,b=p*q+sd(x)*sd(y)*lo,p*q+sd(x)*sd(y)*hi
    return {"00":(1-p-q+a,1-p-q+b),"01":(q-b,q-a),"10":(p-b,p-a),"11":(a,b)}

def fixed_bounds(sig, steps=100000, scale=10**21):
    # g = sum_{k>=1} u^k a_{k-1}/(3k+2).
    # Maintain lower/upper integer enclosures of scale * a_{k-1} * u^k.
    num,den=(1-sig).as_integer_ratio()
    def ceildiv(a,b): return (a+b-1)//b
    l=scale*num//den
    h=ceildiv(scale*num,den)
    low=high=0
    for k in range(1,steps+1):
        m=3*k+2
        low+=l//m
        high+=ceildiv(h,m)
        l=l*(m-1)*num//(m*den)
        h=ceildiv(h*(m-1)*num,m*den)
        if h<=10**6: break
    return F(low,scale),F(high+h,scale)

def check_rank():
    X=list(map(F,['1/2','4/5','5/4','2']))
    Y=[F(51,50)*x for x in X]
    assert len(set(X+Y))==8
    assert all(F(193,1000)<=mu(x)<=F(807,1000) for x in X+Y)
    A=[[None]*4 for i in X]
    for i,x in enumerate(X):
        for j,y in enumerate(Y):
            l,h=fixed_bounds(sigma(x,y))
            l*=sd(x)*sd(y)
            h*=sd(x)*sd(y)
            assert 0<l<=h<1
            A[i][j]=F(round((l+h)*500000),10**6)
            assert max(abs(l-A[i][j]),abs(h-A[i][j]))<=F(2,10**6)
    print("Integer covariance centers in units of one millionth")
    for row in A: print([int(e*10**6) for e in row])
    B=[[(A[i][j]+A[j][i])/2-F(665,10000)*(i==j) for j in range(4)] for i in range(4)]
    # Symmetric elimination, all pivots strictly positive proves positive definiteness.
    pivots=[]
    while B:
        p=B[0][0]
        assert p>0
        pivots.append(p)
        B=[[B[i][j]-B[i][0]*B[0][j]/p for j in range(1,len(B))] for i in range(1,len(B))]
    print("Exact positive pivots:",*[str(x) for x in pivots])
    error=F(2,100)
    slack=F(665,10000)-4*(F(2,10**6)+F(807,1000)*error+error**2)
    assert slack>0
    print("Certified spectral margin above the 2% TV obstruction:",slack)

def coefficients(N):
    # w[k] = Pr(K=k), R[l] = Pr(L>=l).
    w=[F(0)]
    d=[F(1)]
    c=[F(1)]
    R=[F(1)]
    tail=F(1)
    eprev=F(1)
    for n in range(1,N+1):
        w.append(tail*F(2,6*n-1))
        tail-=w[-1]
        c.append(sum(c[n-k]*w[k] for k in range(1,n+1)))
        d.append(d[-1]*F(2*n-1,2*n))
        R.append(c[-1]/d[-1])
        e=sum(c[i]*c[n-i] for i in range(n+1))
        assert (6*n+1)*c[n]-(6*n-3)*c[n-1]==e-eprev
        assert 0 < R[n] <= R[n-1]*F(6*n-2,6*n-1)
        assert tail**3*(n+1)<=1
        eprev=e
    return w,d,c,R

def check_sampler():
    w,d,c,R=coefficients(100)
    for r in [F(0),F(1,9),F(1,4),F(1,2),F(5,6),F(1)]:
        t=4*r*(1-r)
        for n in range(9):
            maj=sum(comb(2*n+1,i)*r**i*(1-r)**(2*n+1-i) for i in range(n+1,2*n+2))
            assert 2*maj-1==(2*r-1)*sum(d[k]*t**k for k in range(n+1))
    points=list(map(F,['1/8','1/5','1/2','1','3/2','2','5']))
    for x,y in product(points,repeat=2):
        p,q=mu(x),mu(y)
        a,b=p*(1-q),q*(1-p)
        D=a+b
        r=a/D
        t=4*r*(1-r)
        g0=sum(w[k]*t**k for k in range(1,len(w)))
        g1=g0+(1-sum(w))*t**len(w)
        if t==1: g0=g1=F(1)
        ref=joint(x,y)
        # Subdivide the added equal mass; the analytic majority identity
        # implies the two discordant masses each lose that same amount.
        for key,base,sign in [('00',(1-p)*(1-q),1),('11',p*q,1),('10',a,-1),('01',b,-1)]:
            l,h=sorted([base+sign*D*g/2 for g in [g0,g1]])
            assert max(l,ref[key][0])<=min(h,ref[key][1])
        if t<1:
            # A separate partial-sum interval for the orienting majority series.
            cl=sum(c[k]*t**k for k in range(len(c)))
            ch=cl+t**len(c)/(1-t)
            assert (1-g1)*cl<=1<=(1-g0)*ch
    print("100 majority tails, 54 binomial identities and 49 four-cell comparisons passed.")

def check_phase():
    # Finite checks for the walk characteristic function and the four-label race.
    w,_,_,_=coefficients(15)
    for z in [F(0),F(1,10),F(1,3),F(3,5),F(99,100),F(1)]:
        # z = cos(delta). Chebyshev recurrence evaluates cos(j * delta).
        T=[F(1),z]
        for k in range(2,31):
            T.append(2*z*T[-1]-T[-2])
        t=z*z
        g=F(0)
        for k in range(1,16):
            walk=sum(comb(2*k,i)*T[abs(2*i-2*k)] for i in range(2*k+1))/4**k
            assert walk==t**k
            g+=w[k]*t**k
            f=(1-g)/2
            labels=[1-g,(1-g)*(g-2*t/5)/2,(1+g)*g*(1-t)/2,t*(1-g)*(3+5*g*g)/40]
            assert all(0<=prob<=1 for prob in labels)
            assert sum(labels)==1-t*(1-f)**3
    print("90 random-walk identities and conditional race decompositions passed.")

if __name__=='__main__':
    ref=joint(F(1),F(1,5))
    for k in sorted(ref): print("P"+k,interval(ref[k]))
    assert F(9,338)<ref['11'][0]<=ref['11'][1]<F(1,26)<F(9,26)
    check_rank()
    check_sampler()
    check_phase()
    print("Checks passed.")
