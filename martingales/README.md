# Passage covariance for one chordal SLE trace

**Research drafts for independent review.** Start with [Two-point passage covariance for chordal SLE near κ = 6](Passage-Crossover.pdf) ([LaTeX](Passage-Crossover.tex), [verifier](check_crossover.py)). The six-page paper derives both estimates below from stopped powers under the original probability law. The proof includes the normalization and the three fixed-parameter regimes.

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

[check_crossover.py](check_crossover.py) verifies algebra in sections 3–6 and the rational inequalities for the bound of 3. [check_critical.py](check_critical.py) checks the earlier tilted argument. [check_passage.py](check_passage.py) checks symbolic identities, the known $8/3$ formula, and numerical matrix blocks. Its [expected output](checks.txt) is unchanged. Its $n=33$ regression tests $\lfloor 2^{3n/4}\rfloor$ when $n$ is not divisible by four. These programs do not prove optional stopping, convergence or the SLE estimates. The repository’s Lean files concern separate finite identities.

To rebuild the PDFs, run the following inside `martingales/` with a full TeX Live installation.

```sh
for paper in Passage-Crossover Passage-Martingales
do
    pdflatex -halt-on-error "$paper.tex"
    pdflatex -halt-on-error "$paper.tex"
done
```
