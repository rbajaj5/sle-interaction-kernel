# Malliavin and Itô calculus for SLE passage signs

**Draft for independent review.** Start with the [critical proof in Markdown](KAPPA6.md) or the [eight-page paper](Passage-Martingales.pdf) and its [LaTeX source](Passage-Martingales.tex). The stochastic estimates remain open to scrutiny. The repository’s Lean files concern other finite identities.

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
| [Critical proof](KAPPA6.md) | Do the finite-time densities and the estimates at the randomized cutoff justify the coefficient and the stronger remainder? |
| [Pages 1–4](Passage-Martingales.pdf#page=1) | Does the Itô representation give the three regimes, including both bounds above six? |
| [Page 5](Passage-Martingales.pdf#page=5) | Do distinct sites give full covariance rank? The uniform memory bound uses the full upper half-plane. |
| [Page 6](Passage-Martingales.pdf#page=6) | Why does the Gaussian probe have a Malliavin derivative while a nonconstant finite-valued sign statistic fails to be in $\mathbb D^{1,2}$? |
| [Pages 7–8](Passage-Martingales.pdf#page=7) | Does a disjoint-window approximation transfer bracket variances to one trace? The matrix parameters $c=1/9$ and $c=1/6$ refer to a particular array at fixed $\kappa$. |

## Independent audit prompt

```text
Try to falsify the kappa = 6 claim. Read martingales/KAPPA6.md and
martingales/Passage-Martingales.tex. Re-derive the sign normalization,
the inner clock, the change of measure and the drift of log H.
Check the lifetime convention and each use of optional stopping.
In particular, test the conditional remaining-time bound, the random
physical cutoff, the replacement of the outer integrand, and the tail.
Can you justify the log coefficient if the explicit remainder fails?
Check both neighboring regimes separately. Look for circular reasoning.
Run the scripts independently. Separate algebraic checks from analytic
proof. Report the first unsupported inference by section, with a repair
or counterexample if possible. Give separate verdicts on the critical
equivalence, the bounded remainder, and the estimates above and below six.
```

## Reproduce

The core kernel tests have no additional dependencies. These optional checks were tested with Python 3.12 and SymPy 1.14. From the repository root, in a Python environment, run

```sh
python3 -m pip install -r martingales/requirements.txt
sh martingales/test.sh
```

[check_critical.py](check_critical.py) differentiates the critical functions and checks the local drift identities and constants. [check_passage.py](check_passage.py) checks symbolic identities across the regimes, encloses the known $8/3$ formula with rational intervals and evaluates independent matrix blocks numerically. The [expected output](checks.txt) covers this second script. No script simulates general SLE or certifies the stochastic limits.

To rebuild the PDF, run `pdflatex -halt-on-error Passage-Martingales.tex` twice inside this directory with a full TeX Live installation.
