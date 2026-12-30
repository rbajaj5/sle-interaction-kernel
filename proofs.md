# Bounds for the two-point passage kernel

Let $z,w$ lie in the upper half-plane. Write $s=|(z-w)/(z-\bar w)|^2$, $u=1-s$, and

$$
G(s)=1-s\,{}_2F_1(1,4/3;5/3;1-s),\qquad H(s)=1-G(s).
$$

The starting point is [Beliaev and Johansson Viklund, Theorem 2.1 and (2.3)](https://arxiv.org/pdf/1012.5206#page=3). For a point $z$ the left-passage probability is $(1+\operatorname{Re}z/|z|)/2$ and its standard deviation is $\operatorname{Im}z/(2|z|)$. Subtracting the product of the marginals in that theorem leaves the product of the two standard deviations times $G(s)$. Complementing both events preserves covariance and gives the same correlation for right passages.

All differentiations below take place on $0<s<1$. Endpoint statements are one-sided limits.

## 1. Positive series and a differential equation

Expand the [Gauss series](https://dlmf.nist.gov/15.2#i) at $u=0$. Define

$$
a_0=1,\quad a_n=\frac{3n+1}{3n+2}a_{n-1},\quad
b_n=a_{n-1}-a_n=\frac{a_{n-1}}{3n+2}\quad(n\ge1).
$$

Then $F(u)=\sum_{n\ge0}a_nu^n=H(s)/s$ and

$$
G(s)=\sum_{n\ge1}b_nu^n,\qquad
b_1=\frac15,\qquad \frac{b_{n+1}}{b_n}=\frac{3n+1}{3n+5}.
$$

Since $\sum_{n\ge1}1/(3n+2)$ diverges, the product defining $a_n$ tends to zero. Thus the $b_n$ sum to one. This proves continuity at both endpoints, strict decrease of $G$, and the truncation error bound $a_m u^{m+1}$ after $m$ terms.

Termwise differentiation is valid on compact subintervals. Comparing coefficients gives

$$
3s(1-s)G'(s)=(1+s)G(s)-(1-s). \tag{1}
$$

Indeed the linear coefficient in $u$ uses $5b_1=1$, and the higher ones reduce to $(3n+5)b_{n+1}=(3n+1)b_n$.

## 2. The Laplacian and rational bounds

Fix $w$ and set $\zeta=(z-w)/(z-\bar w)$. This conformal coordinate maps the upper half-plane onto the unit disk. In this disk, $s=|\zeta|^2$. The Euclidean Laplacian has the same sign in both coordinates since the conformal factor is positive. The radial calculation is

$$
\begin{aligned}
\tfrac14\Delta_\zeta G(|\zeta|^2)
&=(sG')' \\
&=\sum_{k\ge1} k\big((k+1)b_{k+1}-kb_k\big)u^{k-1} \\
&=-\sum_{k\ge2}\frac{k(k-1)b_k}{3k+5}u^{k-1}<0.
\end{aligned}
$$

Thus $G$ is strictly superharmonic off the center. The continuous extension is superharmonic at the center as well, since it attains its maximum there. Equivalently, $H$ is subharmonic. In particular on every closed disk contained in the domain, $G$ at the center dominates its circular mean. These are statements in one point with the other fixed.

Differentiate (1) after dividing by $3(1-s)$ and substitute (1) again. Then

$$
9s(1-s)^2(sG')'=(1+8s+s^2)G-(1-s^2).
$$

The negative sign of the Laplacian gives the upper bound below. For the lower bound take $V$ with the symmetric beta distribution of parameters $(4/3,4/3)$. The moment ratio $\mathbb E[V^{n+1}]/\mathbb E[V^n]=(3n+4)/(3n+8)$ matches $b_{n+2}/b_{n+1}$. Hence

$$
G(s)=\frac{u}{5}\mathbb E\left[\frac1{1-uV}\right]
>\frac{u}{5(1-u/2)}
$$

by strict convexity and $\mathbb E[V]=1/2$. We obtain

$$
L(s)=\frac{2(1-s)}{5(1+s)}<G(s)<
U(s)=\frac{1-s^2}{1+8s+s^2}. \tag{2}
$$

Their difference is $3(1-s)^3/[5(1+s)(1+8s+s^2)]$. Both agree with the first two terms $u/5+u^2/10$. For a second upper bound, $(sG')'<0$ implies $-sG'(s)\le -G'(1)=1/5$. Integration gives $G(s)\le-\log(s)/5$.

## 3. A sharp distortion theorem

Let $A(u)=G(s)/u$. By section 1,

$$
A(u)=\sum_{n\ge0}\frac{a_n}{3n+5}u^n,\qquad
E(s)=\frac{s H'(s)}{H(s)}
=\frac13-\frac23\frac{A(u)}{F(u)}. \tag{3}
$$

The last equality is (1). Give $N=n$ probability $a_nu^n/F(u)$. The ratio $A/F$ is the expectation of $h(N)=1/(3N+5)$, so

$$
u\frac{d}{du}\frac{A}{F}=\operatorname{Cov}(N,h(N))<0.
$$

To see strictness, twice this covariance is the expectation of $(N-N')(h(N)-h(N'))$ for an independent copy $N'$. This product is negative whenever the indices differ. The differentiated series converge for $u<1$.

At $u=0$ the ratio is $1/5$. As $u\uparrow1$, $A\to1$ and $F\to\infty$. Indeed $a_n\ge1/(n+1)$ by induction. Since $u=1-s$, **$E(s)$ decreases strictly from $1/3$ to $1/5$**. Equivalently, $x\mapsto\log H(e^x)$ is strictly concave. The function $-\log H(|\zeta|^2)$ is subharmonic on the punctured disk because its Laplacian is $-4E'(s)>0$. The puncture matters here.

For a holomorphic self-map $f$ of the upper half-plane and distinct $z,w$, let

$$
s'=\left|\frac{f(z)-f(w)}{f(z)-\overline{f(w)}}\right|^2,\qquad
\lambda=s'/s.
$$

The [Schwarz–Pick lemma](https://mathworld.wolfram.com/Schwarz-PickLemma.html) gives $0\le\lambda\le1$. Equivalently, conjugate by the disk coordinates centered at $w$ and $f(w)$ and apply Schwarz's lemma at zero. Since $G$ decreases, $G(s')\ge G(s)$. The inequality is strict for distinct inputs unless $f$ is an automorphism.

For a quantitative statement, fix $0<\lambda<1$. The logarithmic derivative of $H(\lambda s)/H(s)$ with respect to $s$ on the log scale is $E(\lambda s)-E(s)>0$. The limits of this increasing ratio at zero and one are $\lambda^{1/3}$ and $H(\lambda)$, respectively. For the first limit integrate $E(t)$ against $dt/t$ from $s$ to $\lambda s$ and use its limit at zero. Integrating the slope bounds from one to $\lambda$ gives the last inequality in

$$
\boxed{\lambda^{1/3}\le\frac{1-G(s')}{1-G(s)}
\le 1-G(\lambda)\le\lambda^{1/5}.} \tag{4}
$$

The extreme cases $\lambda=0,1$ follow by continuity. For fixed $\lambda$ the first two bounds are optimal. In disk coordinates take $w=0$, $z=\sqrt{s}$, $f(\zeta)=\sqrt{\lambda}\,\zeta$, and let $s$ approach either endpoint. In particular

$$
1-s^{1/5}<G(s)<1-s^{1/3}.
$$

The limiting values of $\log H(s)/\log s$ at one and zero force the optimal exponents. Equation (4) also gives $G(\lambda s)\ge G(s)+(1-G(s))G(\lambda)$.

## 4. Reflection and certified evaluation near coincidence

The differential equation gives $3suH'=(1+s)H-2s$. Consequently

$$
B(s)=\frac{uH(s)}{(su)^{1/3}},\qquad
B'(s)=-\frac23(su)^{-1/3}.
$$

Because $B(1)=0$ by continuity, integration and symmetry give

$$
B(s)+B(1-s)=C,\qquad
C=\frac23\int_0^1[t(1-t)]^{-1/3}\,dt
=\frac{2\Gamma(2/3)^2}{\Gamma(1/3)}.
$$

The last step uses [Euler's beta integral](https://dlmf.nist.gov/5.12#E1). Thus $H(s)\sim Cs^{1/3}$ as $s\downarrow0$. Evaluating the identity at $s=1/2$ eliminates the gamma functions, yielding

$$
uG(s)+sG(u)=1-H(1/2)(4su)^{1/3}. \tag{5}
$$

Put $D=1-H(1/2)(4su)^{1/3}$. Inserting (2) into (5) gives

$$
\frac{D-sU(u)}{u}\le G(s)\le\frac{D-sL(u)}{u}.
$$

With $D$ exact, the width is $(s/u)(U(u)-L(u))=O(s^4)$ at zero. For more precision, [kernel.py](kernel.py) uses the positive series at $s\ge1/2$ and reflects smaller arguments using (5). Every series then has argument at most $1/2$. Rational bisection encloses the cube root. This gives geometric convergence in the number of terms, even arbitrarily close to coincidence. Rational operand sizes still depend on the input.

## 5. What the estimates control

For two points on the upper unit semicircle, write $p=(1-\operatorname{Re}z)/2$ and $q=(1-\operatorname{Re}w)/2$. Then

$$
P_{11}=pq+\tfrac14\operatorname{Im}z\,\operatorname{Im}w\,G(s).
$$

The positive prefactor transfers any pointwise enclosure to $P_{11}$. It changes with the points, so (4) does not imply monotonicity of this raw probability. For instance, a real translation preserves $s$ while translating both points far to the right makes the probability of two right passages tend to zero.

For $z=i$, $w=e^{i(\pi/2+\delta)}$, one has $s=\tan^2(\delta/2)$ and the disagreement probability is $(1-\cos\delta\,G(s))/2$. Section 4 gives the exact leading coefficient

$$
\Pr(X_z\ne X_w)\sim\frac{C}{2^{5/3}}|\delta|^{2/3}.
$$

This explains the fractional power in the [joint sampling note](joint/Joint-Passage.pdf). No claim about space lower bounds for language recognition follows from these analytic estimates.
