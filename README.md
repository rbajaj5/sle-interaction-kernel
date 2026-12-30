# The two-point SLE interaction kernel

How much more correlated do two passage events become when a holomorphic map brings their points closer?

For chordal SLE(8/3) in the upper half-plane from 0 to infinity, take two indicators that the **same curve** passes to the right of two interior points. By [Beliaev and Johansson Viklund, Theorem 2.1](https://arxiv.org/pdf/1012.5206#page=3), their Pearson correlation is

$$
G(s)=1-s\,{}_2F_1(1,4/3;5/3;1-s),\qquad
s=\left|\frac{z-w}{z-\overline w}\right|^2.
$$

Set $G(0)=1$ and $G(1)=0$ by continuity. The three kernel inequalities start from that published formula. The inequalities are deductions for this kernel, with no claim of priority.

## The constant term at κ = 6

The [new paper](martingales/Passage-Constant.pdf) ([source](martingales/Passage-Constant.tex)) asks whether the bounded error in the crossover estimate actually converges. For signs on one chordal trace it gives the proposed limit

$$
\lim_{R\to\infty}\left(R C_6(R)-\frac{K_6^2}{3}\log R\right)
=\frac{8+12\log 3}{I^2}=0.3990451024824349\ldots,\qquad
I=\int_{\mathbb R}(1+v^2)^{-2/3}\,dv.
$$

The stopped powers account for the early part. The remaining covariance is evaluated by conditioning on a rare passage sign near a boundary point. See the [audit prompt](martingales/README.md#constant-term-audit-prompt) and [independent calculations](martingales/check_constant.py). The proof is a draft for review.

## Two-point passage near κ = 6

The [standalone paper](martingales/Passage-Crossover.pdf) studies the two passage signs at $i$ and $iR$ for one chordal trace. Write $C_\kappa(R)=\mathbb E[X_iX_{iR}]$ and $K_\kappa=2\sqrt{\kappa}/\int_{\mathbb R}(1+v^2)^{-4/\kappa}\,dv$. The draft gives an explicit critical bound and a uniform estimate through six. For every $R>1$ it claims

$$
\left|R C_6(R)-\frac{K_6^2}{3}\log R\right|\le 3 .
$$

The crossover occurs on a scale of $1/\log R$ in $\kappa$. See the [LaTeX source](martingales/Passage-Crossover.tex), [symbolic checks](martingales/check_crossover.py) and [independent audit prompt](martingales/README.md#independent-audit-prompt). The [earlier argument](martingales/KAPPA6.md) uses a change of measure. The [companion paper](martingales/Passage-Martingales.pdf) also studies Gaussian probes and finite-dimensional measurements. These drafts are open for review.

## Three results

**1. The sign of the Laplacian.** Fix one point. The kernel is superharmonic in the other point. Its defect $H=1-G$ is subharmonic. A direct consequence, together with Jensen's inequality, is the elementary enclosure

$$
\frac{2(1-s)}{5(1+s)} \le G(s) \le
\frac{1-s^2}{1+8s+s^2}.
$$

Its width is cubic in $1-s$ at the far endpoint. A reflection identity in the [proofs](proofs.md) gives an enclosure of width $O(s^4)$ near coincidence.

**2. Sharp Schwarz–Pick distortion.** A holomorphic self-map of the upper half-plane takes the squared pseudohyperbolic distance $s>0$ to $s'=\lambda s$ with $0\le\lambda\le1$. For fixed $\lambda$, the first and middle bounds below are best possible over all initial separations.

$$
\lambda^{1/3}\le\frac{1-G(s')}{1-G(s)}
\le 1-G(\lambda)\le\lambda^{1/5}.
$$

In particular $G(s')\ge G(s)$. This concerns the normalized correlation. The individual passage probabilities also change under a general self-map.

**3. Sharp power bounds.** The logarithmic slope of the defect decreases strictly from $1/3$ to $1/5$. It follows that

$$
1-s^{1/5}\le G(s)\le1-s^{1/3}.
$$

Both exponents are optimal among bounds of the displayed form. Near coincidence the leading term is $1-G(s)\sim 1.36892681195945\,s^{1/3}$.

## Worked example

At $z=i$ and $w=(12+5i)/13$, the squared distance is $4/9$. The elementary bounds give $2/13<G(4/9)<13/77$. The interval evaluator gives

$$
0.16059162357129873 < G(4/9) < 0.16059162357129874.
$$

The joint probability of two right passages is $(1+5G(4/9))/52$, about $0.03467227$. The [companion note](joint/Joint-Passage.pdf) examines which qubit measurements can produce that law across settings. It treats a different sampling problem from [Say's language recognition problem](https://arxiv.org/abs/2612.42871).

## Reproduce the calculations

Python 3.10 or newer is sufficient for the core interval calculations. The core has no third-party dependencies.

```sh
python3 kernel.py 4/9 --places 17
python3 kernel.py 1e-36 --places 25
python3 verify_kernel.py
python3 joint/verify.py
```

For the core kernel and joint-passage suite, install Lean 4.24.0 and run `sh test.sh`. The Lean files use the standard library. They check finite algebraic steps. The analytic proofs, including convergence, potential theory and the comparison argument, are written in [proofs.md](proofs.md).

| File | Purpose |
| --- | --- |
| [proofs.md](proofs.md) | Derivations, end behavior, and sharpness |
| [kernel.py](kernel.py) | Certified rational bounds, including the near-diagonal regime |
| [verify_kernel.py](verify_kernel.py) | Exact arithmetic tests and independent comparisons |
| [Kernel.lean](Kernel.lean) | Machine-checked polynomial identities |
| [joint/](joint/) | Earlier qubit note, source, simulator, and finite checks |

The simulator reports unresolved trials under a cutoff. The interval calculations above use no simulation.
