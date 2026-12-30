# Why a logarithm appears at κ = 6

**Research draft for independent review.** This separate argument strengthens the critical line on pages 1–4 of the [note](Passage-Martingales.pdf) to a proposed bounded remainder. The [LaTeX source](Passage-Martingales.tex) includes the neighboring regimes. The Gaussian Malliavin calculation is independent of this proof.

**Stronger result.** The [standalone paper](Passage-Crossover.pdf) ([source](Passage-Crossover.tex)) gives the bound of $3$ and the uniform crossover estimate by a different argument. This note preserves the earlier proof and its original constant for comparison.

## Claim

Run one chordal $\mathrm{SLE}_6$ in the upper half-plane from zero to infinity. Let $X_z=+1$ if the trace passes to the right of $z$, and $-1$ otherwise. Use [Schramm’s winding convention, Theorem 2 and Lemma 3](https://arxiv.org/pdf/math/0107096#page=3). Reflection makes both signs at $i$ and $iR$ fair. Write

$$
I=\int_{\mathbb R}(1+v^2)^{-2/3}\,dv,\qquad
K=2\sqrt6/I,\qquad C_6(R)=\mathbb E[X_iX_{iR}].
$$

For every $R>1$ the proposed bound is

$$
\boxed{\left|R C_6(R)-\frac{K^2}{3}\log R\right|\le 68+25K^2.}
$$

Thus the sign covariance is $(K^2/3)(\log R)/R+O(1/R)$. For zero-one indicators divide the covariance by four. All logarithms are natural. The constants in the error bound are deliberately loose.

## 1. The two sites use the same Brownian driver

Put $W_t=\sqrt6 B_t$, $\partial_t g_t(z)=2/(g_t(z)-W_t)$ and $Z_t(z)=g_t(z)-W_t=x_t+iy_t$. Before swallowing put $v_t=x_t/y_t$. Schramm’s formula and the domain Markov property give

$$
m_t(z)=\mathbb E[X_z\mid\mathcal F_t]
=1-\frac{2}{I}\int_{-\infty}^{v_t}(1+w^2)^{-2/3}\,dw .
$$

Freeze the martingale at the resolved sign after swallowing. Since $dv_t=4v_t\,dt/|Z_t|^2-\sqrt6\,dB_t/y_t$, Itô’s formula cancels the drift and gives

$$
dm_t(z)=a_z(t)\,dB_t,\qquad a_z(t)=K y_t^{-1}(1+v_t^2)^{-2/3}
$$

with $a_z=0$ after swallowing. Localize before the lifetime, then use boundedness of $m_t$ and the isometry. Thus

$$
C_6(R)=\mathbb E\int_0^\infty a_i(t)a_{iR}(t)\,dt .
$$

At a bounded stopping time $S$ the expected integral after $S$ equals $\mathbb E[(X_i-m_S(i))X_{iR}]$. This lies between zero and $\mathbb E[1-m_S(i)^2]$ since both integrands are nonnegative and $\mathbb E[|X_i-m_S(i)|\mid\mathcal F_S]=1-m_S(i)^2$.

## 2. The inner clock and the finite-time density

Use the clock $s(t)=\int_0^t |Z_u(i)|^{-2}\,du$ up to the inner lifetime. Write $t_s$ for its inverse and $t_\infty$ for that lifetime. The clock runs to infinity. Indeed $y_{t_s}=e^{-2s}$ rules out finite swallowing at finite $s$. At infinite lifetime, finite total $s$ would force a finite limit of $\log|Z|$ since its drift variation and quadratic variation are bounded by constants times $s$. A positive finite limiting $|Z|$ contradicts finite total $s$.

Set $U_s=\operatorname{arsinh}v_{t_s}$, $H_s=|Z_{t_s}(i)|$ and $J_s=\cosh^{-1/3} U_s$. Reversing the sign of the time-changed Brownian motion gives

$$
dU_s=\sqrt6\,d\beta_s+\tanh U_s\,ds,\qquad
H_s=e^{-2s}\cosh U_s,\qquad dt_s=H_s^2\,ds .
$$

The identities that make six special are

$$
a_i(t_s)=KJ_s/H_s,\quad M_s=H_sJ_s=e^{-2s}\cosh^{2/3}U_s,\quad
\frac{dM_s}{M_s}=\frac{2\sqrt6}{3}\tanh U_s\,d\beta_s .
$$

For general $\kappa$ the relative drift on page 2 of the note is $\kappa-6$. Here the relative volatility is bounded and $M_0=1$. Use $M_s$ as a density on each finite horizon. Equivalently, on canonical path space solve the [Girsanov](https://cims.nyu.edu/~bauerschmidt/teaching/sc2019/notes.pdf#page=74) diffusion with drift $5\tanh U$ and volatility $\sqrt6$. Denote this law by $\mathbb P_*$ and the clock filtration by $\mathcal G_s$.

For a clock stopping time $\sigma$ and nonnegative progressively measurable $Y$, Tonelli at deterministic times gives

$$
\mathbb E\int_0^\sigma M_sY_s\,ds=\mathbb E_*\int_0^\sigma Y_s\,ds .
$$

At a stopping time $\tau$ first restrict to $\{\tau\le n\}$, use the density at $n$, and then take a monotone limit. For example $\mathbb E[M_\tau\mathbf1_{\{\tau\le n\}}]=\mathbb P_*(\tau\le n)$. No density at infinity is needed. The original driver up to $t_s$ can be reconstructed from the clock path since

$$
W_{t_s}=2\int_0^s\operatorname{Re} Z_{t_u}(i)\,du-\operatorname{Re} Z_{t_s}(i),\qquad
Z_{t_s}(i)=e^{-2s}(\sinh U_s+i).
$$

## 3. Time to reach radius R under the tilted law

Let $\tau=\inf\{s:H_s=R\}$. Under the tilted law,

$$
d\log H_s=(3-2\operatorname{sech}^2 U_s)\,ds+\sqrt6\tanh U_s\,d\beta_s^* .
$$

The drift is between one and three. Stop at $\tau\wedge n$. Since $\log H_0=0$ and $\log H\le\log R$ until $\tau$, we get $\mathbb E_*\tau\le\log R$. The stopped martingale part is bounded in $L^2$ by the expected bracket bound $6\mathbb E_*\tau$. Optional expectation therefore holds at every $\sigma\le\tau$. On $\{u<\tau\}$ this gives

$$
\mathbb E_*[\tau-u\mid\mathcal G_u]\le\log(R/H_u).
$$

The tilted generator $3\partial_{xx}+5\tanh x\,\partial_x$ applied to $\operatorname{sech}x$ is $(-3+\tanh^2 x)\operatorname{sech}x\le-2\operatorname{sech}x$. Integration to deterministic horizons and monotone convergence give $\mathbb E_*\int_0^\infty\operatorname{sech}^2 U_s\,ds\le1/2$. Hence

$$
0\le3\mathbb E_*\sigma-\mathbb E_*\log H_\sigma\le1,\qquad
\log R\le3\mathbb E_*\tau\le\log R+1 .
$$

For $\alpha>0$ the drift of $H^\alpha$ is at least $\alpha H^\alpha$. Apply Itô at $\tau\wedge n$ and pass to the limit to get

$$
\mathbb E_*\int_0^\tau H_s^\alpha\,ds\le (R^\alpha-1)/\alpha .
$$

Put $A_s=\int_0^sH_u\,du$. By Tonelli and the conditional remaining time bound,

$$
\mathbb E_*\int_0^\tau A_s\,ds
\le \mathbb E_*\int_0^\tau H_u\log(R/H_u)\,du
\le \frac{2\sqrt R}{e}\mathbb E_*\int_0^\tau\sqrt{H_u}\,du
\le \frac{4R}{e}.
$$

The middle inequality uses $\sqrt x\log(1/x)\le 2/e$ for $0<x\le1$.

## 4. A single randomized cutoff

Independently draw $V$ uniformly on $[R^2/16,R^2/8]$ under both laws. Reveal it at time zero. Let $\sigma$ be the earlier of $\tau$ and the first clock time with $t_s=V$, using infinity for an absent hit. In physical time $S=t_\sigma=\min(t_\tau,V)$, where a missed level means $t_\tau=t_\infty$. All stopping arguments may first condition on $V$. Under the tilted law $\tau$ is finite almost surely.

At the level cutoff the logarithmic deficit vanishes. On the other event average over the independent cutoff using $dt_s=H_s^2\,ds$ and $x\log(1/x)\le1/e$ to get

$$
\mathbb E_*\log(R/H_\sigma)
\le\frac{16}{R^2}\mathbb E_*\int_0^\tau H_s^2\log(R/H_s)\,ds
\le\frac{16}{e}.
$$

It follows from section 3 that $|\mathbb E_*\sigma-(\log R)/3|\le16/(3e)$.

## 5. The contribution before the cutoff

Set $D_s=R a_{iR}(t_s)/K$ before $\sigma$. Sections 1 and 2 give

$$
R\,\mathbb E\int_0^S a_i(t)a_{iR}(t)\,dt=K^2\mathbb E_*\int_0^\sigma D_s\,ds .
$$

Here $t_s\le R^2/8$, so $\operatorname{Im}g_{t_s}(iR)\ge R/\sqrt2$ by differentiating its squared height. Thus $|g_{t_s}(iR)-iR|\le2\sqrt2\,t_s/R$. Also $|W_{t_s}|\le H_s+2A_s$ by the driver reconstruction and $t_s\le R A_s$ since $H\le R$.

Write $\xi+i\eta=Z_{t_s}(iR)/R$. Then $1/\sqrt2\le\eta\le1$ and $D_s=\eta^{-1}(1+(\xi/\eta)^2)^{-2/3}$. Using $1-(1+w^2)^{-2/3}\le |w|$ yields

$$
|D_s-1|\le\sqrt2|1-\eta|+2|\xi|
\le (2H_s+14A_s)/R .
$$

Indeed $4+4\sqrt2+4<14$. Integrating with section 3 gives $\left|\mathbb E_*\int_0^\sigma D_s\,ds-\mathbb E_*\sigma\right|\le2+56/e$.

## 6. The tail and the constant

Before swallowing, $1-m_{t_s}(i)^2\le4J_s$. For $|v|\le1$ use $J_s\ge2^{-1/6}$. For $|v|\ge1$ the smaller conditional probability is at most $3|v|^{-1/3}/I$, while $I\ge6\cdot2^{-2/3}$ by integrating over both tails and $J_s\ge2^{-1/6}|v|^{-1/3}$.

If the inner lifetime is reached the error is zero. At the level cutoff the expected contribution of $J_\tau$ is at most $1/R$, since $J_\tau=M_\tau/R$ and section 2 applies. At the uniform cutoff the contribution is bounded by

$$
\frac{16}{R^2}\mathbb E\int_0^\tau J_sH_s^2\,ds
=\frac{16}{R^2}\mathbb E_*\int_0^\tau H_s\,ds\le\frac{16}{R}.
$$

Hence the unscaled tail is at most $4(1+16)/R$. Combining the two parts gives

$$
\left|R C_6(R)-K^2(\log R)/3\right|
\le 68+K^2\left(2+\frac{56}{e}+\frac{16}{3e}\right)
\le 68+25 K^2
$$

using $e>8/3$. This concludes the proposed proof. The [checks](check_critical.py) verify local identities and arithmetic. The probabilistic passages to unbounded times still need human review.
