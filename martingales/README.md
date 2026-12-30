# Passage covariance for one chordal SLE trace

## The single logarithm in the derivative at six

[Passage-Linear.pdf](Passage-Linear.pdf) · [LaTeX](Passage-Linear.tex) · [verifier](check_linear.py) · [output](linear-checks.txt)

For $I=\mathrm B(1/2,1/6)$ and $L=\log R$, the proposed expansion for **sign covariance** is

$$
R\left.\partial_\kappa C_\kappa(R)\right|_6
=\frac{4L^2}{3I^2}
+\frac{(8+12\log 3)/3-(32/9)(\log 2+\pi/\sqrt 3)}{I^2}L
+D+O(R^{-1/100}).
$$

The single-log coefficient is **−0.03489627113170136…**. The explicit crossover gives −0.167911305292513… and the critical constant contributes +0.133015034160812… through the height factor. Divide by four for indicators. The constant $D$ has no numerical evaluation here.

This is a research draft. It relies on [the critical constant](Passage-Constant.tex), [the stopped powers](Passage-Crossover.tex) and [the earlier response estimates](Passage-Response.tex). The argument compares two heights uniformly for $5.9\le\kappa\le6.1$ before taking parameter differences. Equation (2) also gives existence of the limit of $R^\delta C_\kappa(R)$ for fixed $6<\kappa\le6.1$.

### Audit the single logarithm

1. Verify the quadratic Taylor bound (3) against the estimates after (18) in *Passage-Response*. Recompute (4) with the height factor retained.
2. Check (6)–(9), especially the stopping tails across the real lifetime. Verify the uniform chart estimate behind (11) and the finite-clock law change in (12).
3. Check the weighted hit moments and all powers in (14) at the same radius fraction for both heights. Then audit the dyadic secant argument on page 2 and the critical constant separately.
4. Run `sh martingales/test.sh` from the repository root. The new checks cover algebra, quadrature and two-height differences on a model. They do not verify the stochastic estimates.

## Perturbing κ around six

[Passage-Response.pdf](Passage-Response.pdf) · [LaTeX](Passage-Response.tex) · [verifier](check_response.py) · [output](response-checks.txt)

For two passage signs on the same trace the first response note derives

$$
\left.\partial_\kappa C_\kappa(R)\right|_{\kappa=6}
=\frac{4}{3I_{2/3}^2}\frac{(\log R)^2}{R}
+O\left(\frac{\log R}{R}\right).
$$

The coefficient is **0.02511690551019…** for signs, one quarter of that for indicators. Equation (2) controls finite perturbations. The proof uses a common-translation derivative in a chart built from four reciprocal points. It avoids differentiating the bounded crossover remainder. The previous critical constant and its proposed correction are independent of this calculation.

### Independent audit

1. Reconstruct the cubic interpolation chart in Section 2. Check its uniform weak Hörmander condition as the reciprocal points coalesce or tend to zero. Check the hypotheses of [Theorem B.1](https://doi.org/10.5802/ahl.93).
2. Check the killed potential equation, combined clock, and terminal terms in (4)–(8). Verify that (13) controls the spatial derivative of the separated expansion.
3. Recompute both contributions on page 7 including the generator term. Look for losses of a logarithm in (14)–(18). Check the finite-parameter bounds on page 10 separately.
4. Run `python3 check_response.py` here. The secant bounds use the earlier stopped-power inequalities. They check a different limit from the fixed-height derivative. The analytic proof awaits independent review.

[Bonk, Complex Analysis, §13](https://www.math.ucla.edu/~mbonk/complana.pdf#page=108) is cited for the hyperbolic-distance interpretation in Section 3 of the critical rate note. Schwarz–Pick applies to the inverse transition.

## A quantitative refinement for review

[Passage-Rate.pdf](Passage-Rate.pdf) · [LaTeX](Passage-Rate.tex) · [checks](check_rate.py) · [output](rate-checks.txt)

The note proposes the following refinement of [the centered limit](https://github.com/rbajaj5/sle-interaction-kernel/commit/819d2ae1100362a3eb54056f2dc971d3f473e59d) for signs on a single trace.

$$
R C_6(R)-\frac{K^2}{3}\log R-\frac{8+12\log 3}{I^2}
=\frac{8}{27\sqrt{3}\,\pi R}+O\!\left(R^{-14/13}(\log R)^{37/13}\right).
$$

The normalized Section 9 remainder starts with $-4Ix/27$. In matching, its contribution cancels the leading horizontal shift of the reflected outer point. The predicted coefficient of $1/R$ comes from the signed driver mean.

- Pages 2–3 compute the finite part and its horizontal derivative.
- Pages 4–6 bound the error in Lemma 2 using a symmetric covariance estimate. Page 10 identifies the limit directly using Lemmas 1 and 3.
- Pages 7–9 derive the signed driver correction and balance the errors at $L=R^{6/13}(\log R)^{12/13}$. The stronger endpoint estimate on page 9 is conditional.

For review, check the uniform drift margin in (8), the accumulated distortion and stopping tails in (9)–(10), and the sign of the product cross term in (14). [Mark Sellke’s 2016 exposition](https://math.mit.edu/research/undergraduate/urop-plus/documents/2016/Sellke.pdf), Sections 2.2–2.4, gives background on the force-point convention used before collision.

Run both checks from this directory with Python 3, SymPy and mpmath.

~~~sh
python3 check_constant.py
python3 check_rate.py
~~~

The scripts verify identities and quadrature. The stochastic proof is a research draft awaiting independent review.

## The critical constant

[The constant term in two-point passage for chordal SLE₆](Passage-Constant.pdf) · [LaTeX](Passage-Constant.tex) · [verifier](check_constant.py) · [sample output](constant-checks.txt)

The ten-page draft proposes the second-order asymptotic

$$
C_6(R)=\frac{K_6^2}{3R}\left(\log R+1+\frac32\log 3\right)+o(R^{-1}).
$$

This addresses the critical limit left open in the crossover paper. The limit of the centered **sign** covariance after scaling is $0.3990451024824348876\ldots$. Divide by four for indicators. The original draft leaves the rate open. The later single-log note addresses existence of the supercritical limit for $6<\kappa\le6.1$.

| Part of the proof | Main question |
| --- | --- |
| [Sections 2–4](Passage-Constant.pdf#page=2) | What do the stopped powers contribute at radius $\varepsilon R$, and what survives the random cutoff? |
| [Sections 5–6](Passage-Constant.pdf#page=5) | Can the outer lifetime coincide with the boundary hit? Does the rare-sign conditioning converge locally uniformly? |
| [Sections 7–8](Passage-Constant.pdf#page=7) | Does the integral have zero generator, remain bounded at all singularities, and match the terminal values? |
| [Sections 9–10](Passage-Constant.pdf#page=9) | Do both finite parts combine with the stated normalization and the right order of limits? |

## Constant term audit prompt

```text
Independently referee martingales/Passage-Constant.tex at the supplied
commit. Try to disprove the claimed centered limit (8+12 log 3)/I^2
for two right-passage signs on a single chordal SLE6 trace.

Reconstruct the stopped power, the tilted occupation B and the
intermediate-radius split (1)–(7). Check every use of conditioning,
optional stopping, Tonelli and dominated convergence. Track the
uniformity of all errors in R and epsilon.

Prioritize Lemmas 1–3. In the killed boundary diffusion (8), can
the outer point be swallowed at precisely the boundary hit? Audit
the conditional-probability argument in (9). Derive the rare-event
density and the factor 12/I in (10). Verify convergence for varying
outer points and justify removal of the auxiliary stopping time.

Derive (11) independently. Check (12) by direct differentiation.
Check the three real intervals, the endpoint fluxes, boundedness
at infinity and the terminal values on both swallowing events.
Do not extend a theorem restricted to kappa <= 4 by assumption.

Recompute the expansion (13)–(14), the gradient estimate and
the cancellation of log epsilon and pi sqrt(3). Try to find
an illicit exchange of the R and epsilon limits. Run
python3 martingales/check_constant.py and reproduce the algebra
independently. Distinguish numerical evidence from proof.

Give separate verdicts on existence, exact value, normalization
and prior literature. Identify the first unsupported inference
by section and equation. Give a rigorous repair or counterexample
if possible. Disclose any inaccessible files.
```

## The crossover estimate

See [Two-point passage covariance for chordal SLE near κ = 6](Passage-Crossover.pdf) ([LaTeX](Passage-Crossover.tex), [verifier](check_crossover.py)). The six-page paper derives both estimates below from stopped powers under the original probability law. The proof includes the normalization and the three fixed-parameter regimes.

- Theorem 1 gives $\left|R C_6(R)-(K_6^2/3)\log R\right|\le 3$ for every $R>1$.
- Theorem 2 gives the following estimate uniformly for $\kappa$ in each compact $D\subset(4,8)$ and $R>1$, where $a=2(\kappa-6)/\kappa$.

$$
R C_\kappa(R)=K_\kappa^2\,\frac{R^a-1}{\kappa-6}+O_D(R^a).
$$

The quotient at six means $(\log R)/3$. In the window $\kappa=6+z/\log R$ the leading term for $RC_\kappa(R)$ becomes $K_6^2\log R\,\Phi(z)$ with error $O_B(1)$ for $|z|\le B$ as $R\to\infty$. Here $\Phi(z)=(e^{z/3}-1)/z$ for $z\ne0$ and $\Phi(0)=1/3$.

The [earlier critical proof](KAPPA6.md) uses a finite-horizon Girsanov density and gives the larger constant $68+25K_6^2$. The [eight-page companion paper](Passage-Martingales.pdf) ([source](Passage-Martingales.tex)) develops the Malliavin and Itô calculations. All stochastic arguments are open for scrutiny.

## What changes at κ = 6?

For one chordal SLE trace in the upper half-plane, let $C_\kappa(R)$ be the covariance of the two **signs** for right passage at $i$ and $iR$. Write $K_\kappa=2\sqrt{\kappa}/\int_{\mathbb R}(1+v^2)^{-4/\kappa}\,dv$. The proposed asymptotics as $R\to\infty$ at fixed $\kappa$ are

$$
\begin{aligned}
C_\kappa(R)&\sim K_\kappa^2/((6-\kappa)R) && (0<\kappa<6),\\
C_6(R)&\sim (K_6^2/3)(\log R)/R,\\
C_\kappa(R)&\asymp R^{-(12/\kappa-1)} && (6<\kappa<8).
\end{aligned}
$$

Above six the claim is two-sided bounds up to constants. The [critical proof](KAPPA6.md) uses a separate cutoff argument to propose an explicit $O(1/R)$ remainder at six. The formula for $\kappa=8/3$ gives the independent check $C_{8/3}(R)\sim4/(5R)$ from the [known kernel](../proofs.md).

## What to review

| Location | Question |
| --- | --- |
| [Standalone paper, sections 2–3](Passage-Crossover.pdf#page=2) | Does (5) handle missed levels and finite swallowing? Check the logarithmic test function in (7). |
| [Sections 4–5](Passage-Crossover.pdf#page=4) | Check the weighted outer integrand, the scaled tail in (8), the loss in (11) and the uniformity of all constants. |
| [Section 6](Passage-Crossover.pdf#page=6) | Verify both one-sided bounds, especially the conditional variance comparison and the rational lower bound for the normalization integral. |
| [Earlier critical proof](KAPPA6.md) | Can the result be checked independently using the tilted clock? |
| [Companion paper, pages 1–4](Passage-Martingales.pdf#page=1) | Does the alternate proof give both bounds above six? |
| [Page 5](Passage-Martingales.pdf#page=5) | Do distinct sites give full covariance rank? Which site sets suffice for the packing argument? |
| [Page 6](Passage-Martingales.pdf#page=6) | Why does the Gaussian probe have a Malliavin derivative while a nonconstant finite-valued sign statistic fails to be in $\mathbb D^{1,2}$? |
| [Pages 7–8](Passage-Martingales.pdf#page=7) | Does a disjoint-window approximation transfer bracket variances to one trace? The matrix parameters $c=1/9$ and $c=1/6$ refer to a particular array at fixed $\kappa$. |

## Independent audit prompt

```text
Independently referee martingales/Passage-Crossover.tex at the supplied
commit. Attempt to falsify Theorems 1 and 2 and Corollary 3. Use the
same trace for both points. Derive the normalization and clock from
Schramm's winding convention. Check (1)–(5), including killing, missed
levels and all limiting steps. Derive (6) and the critical identity (7)
without assuming continuity of an unstopped integral in kappa.

Attack the uniform physical cutoff in (8), both terms of the tail,
the deterministic outer approximation (9), and the time integrals in
(10)–(11). Track constants on arbitrary compact subsets of (4,8).
Test the moving window kappa = 6 + z/log R uniformly for bounded z,
including z = 0. Check the separate positive lower bound above six.

At six, verify the occupation table, the derivative comparison yielding
1-m^2 <= (12/I) J, the cubic bound I > 7.259 and the arithmetic for
both signs of the error at all R > 1. If 3 fails, decide separately
whether a bounded remainder, the coefficient and the log law survive.

Reimplement the essential algebra, then run sh martingales/test.sh.
Use KAPPA6.md only as an independent comparison. Also check the
packing hypothesis in Passage-Martingales.tex and the n=33 regression
in check_passage.py. Distinguish executed checks from analytic proofs.
For every gap identify the exact section or equation and give a repair
or counterexample. Report separate verdicts. Disclose inaccessible files.
```

## Reproduce

The core kernel tests have no additional dependencies. These optional checks were tested with Python 3.12 and SymPy 1.14. From the repository root, in a Python environment, run

```sh
python3 -m pip install -r martingales/requirements.txt
sh martingales/test.sh
```

[check_constant.py](check_constant.py) checks the boundary generator and its flux, the integral transformation, two quadratures of the outer observable and the inner and outer constants. Run it with `python3 martingales/check_constant.py` from the repository root. [constant-checks.txt](constant-checks.txt) records a 55-digit mpmath run. The printed zeros are symbolic residuals. Integral values are numerical approximations.

[check_crossover.py](check_crossover.py) verifies algebra in sections 3–6 and the rational inequalities for the bound of 3. [check_critical.py](check_critical.py) checks the earlier tilted argument. [check_passage.py](check_passage.py) checks symbolic identities, the known $8/3$ formula, and numerical matrix blocks. Its [expected output](checks.txt) is unchanged. Its $n=33$ regression tests $\lfloor 2^{3n/4}\rfloor$ when $n$ is not divisible by four. These programs do not prove optional stopping, convergence or the SLE estimates. The repository’s Lean files concern separate finite identities.

To rebuild the PDFs, run the following inside `martingales/` with a full TeX Live installation.

```sh
for paper in Passage-Constant Passage-Crossover Passage-Martingales Passage-Rate Passage-Response Passage-Linear
do
    pdflatex -halt-on-error "$paper.tex"
    pdflatex -halt-on-error "$paper.tex"
done
```
