# Joint SLE passage and qubit measurements

Start with **Joint-Passage.pdf**. The note takes the SLE two-point formula as input. It derives a restriction on fixed detectors, a rank test for bounded memory, an adaptive sampling algorithm, and phase query bounds on a one-parameter family. Joint-Passage.tex is the source. The cited papers are linked on page 6.

For positive x = tan(θ/2) and y = tan(φ/2), use points exp(iθ), exp(iφ) on the upper unit semicircle. The source qubits are proportional to |0⟩ + x|1⟩ and |0⟩ + y|1⟩. The first bit records passage to the right of the first point and the second bit refers to the second point, on a single trace. The source model assumes access to independent new preparations with real, nonnegative amplitudes. Cloning an unknown input is never required.

## Reproduce the checks

The Python tools require Python 3.10 or newer and use the standard library. Use a normal interpreter with assertions enabled. Joint.lean uses the Lean 4.24.0 standard library. The included lean-toolchain pins the version for elan. With both tools in PATH, run the following inside the extracted directory.

```sh
sh test.sh
```

The components can also be run separately.

```sh
python3 verify.py
python3 correlation.py 1 1 1 5 --terms 70
python3 sampler.py 1 1/5 --trials 500 --seed 1729
python3 sampler.py 1 1 --trials 500 --seed 1729
lean Joint.lean
```

- **verify.py** encloses all four probabilities for the worked example, checks each covariance enclosure for the 16 distinct-setting pairs, and verifies the four positive pivots and the 2% total variation obstruction with rational arithmetic. It also checks majority coefficients, binomial identities, overlapping probability enclosures for 49 settings, and finite walk and race identities. The saved output is in verification.txt.
- **correlation.py** accepts four positive integers U V R S for x = U/V and y = R/S. It bounds the Pearson correlation. This quantity differs from the joint probability of two ones.
- **sampler.py** simulates the measurement protocol on pages 3–4 using exact rational probabilities and a seeded pseudorandom generator. The parameters supply Born probabilities to the emulator. The mathematical protocol only uses measurement results, rational coins and fresh preparations. No hardware run is claimed.
- **Joint.lean** checks eight finite algebraic or arithmetic claims, including a proof-carrying function for the final numerical inequality. The printed axiom lists are saved in lean.txt. The analytic estimates, SLE theorem, quantum operations, matrix reasoning, and infinite probability arguments remain mathematical proofs in the note or cited literature. The numerical tests do not substitute for them.

## Read the simulation output

An ideal run halts almost surely, with infinite mean cost if the first pair can enter the unequal branch. The emulator caps preparations with --max-pairs and the available majority tail index with --max-majority. A question mark records an unresolved trial. Keep those trials in the denominator. Dropping them can introduce substantial selection bias. For example, at x = y the completed shots can only be 00 or 11.

The construction on page 6 gives a separate approximation theorem for a phase oracle. The code tests finite identities used there. It does not implement that full approximation scheme. The optimal expected call count in the note is evaluated at equality under a uniform accuracy requirement along the midpoint slice. It is a different task from deciding membership in FIBONACCI.

## Resources in the rank test

All shared memory is included in the dimension bound. Extra shared randomness can change the conclusion. In particular a shared sample of the full curve immediately supplies the two classical passage indicators. The test has no implication of Bell nonlocality.
