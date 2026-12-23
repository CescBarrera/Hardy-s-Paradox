# Generalized Hardy's Paradox

📄 **[Read the full document (PDF)](hardy_paradox.pdf)**

**Local realism, weak values and the experiment with photons.**

Hardy's paradox shows, without using any inequality, that the predictions of quantum mechanics cannot be reproduced by a local realistic theory. An electron and a positron cross two overlapping Mach–Zehnder interferometers. If they meet in the shared region they annihilate, and yet they are sometimes detected in a combination that, by classical reasoning, would require both of them to have been there.

This work studies a generalized version, with arbitrary beam splitters and a partial annihilation described by a probability $\eta$ and a phase $\varphi$.

## Contents

1. Local realism, setup, and evolution of the state through the interferometers.
2. Detection probabilities, maximum probability of the paradox, and entanglement of the final state.
3. Weak values of all the path occupations for general parameters.
4. MATLAB simulations: Gaussian pointer from the weak to the strong regime, two independent pointers, and a run-by-run Monte Carlo.
5. Comparison with the photonic experiment of Lundeen and Steinberg (2009), and fit of the efficiency of their two-photon switch.
6. The debate about the interpretation of weak values.

## Main results

- With total annihilation, the probability of the paradoxical outcome is maximal when $\alpha^2$ equals the inverse of the golden ratio, reaching about 9% of the surviving pairs (1/12 in the symmetric case).
- The weak values for the postselection $(D_-, D_+)$ depend only on $\eta$ and $\varphi$, not on the beam splitters. In the ideal case, the pair in the outer paths has the anomalous value $-1$.
- The partial annihilation model reproduces the joint weak values measured by Lundeen and Steinberg with $\eta = 0.852^{+0.049}_{-0.065}$ and $\varphi = \pi$, in agreement with the efficiency they measured independently for their switch ($85 \pm 3$%).

> The data only fix one combination of $\eta$ and $\varphi$, so the fitted $\eta$ is the maximum compatible with them, reached at $\varphi = \pi$. The deviations in the completeness sums of the data are not explained by this model.

## Repository structure

| Path | Content |
|---|---|
| `hardy_paradox.pdf` | Full document (in English) |
| `src/hardy_paradox.tex` | LaTeX source |
| `src/State_evolution.m` | State step by step and detection probabilities |
| `src/Weak_values.m` | Numerical weak values of the path occupations |
| `src/Gaussian_pointer.m` | Gaussian pointer, from weak to strong measurement |
| `src/Two_pointers.m` | Joint weak values from the correlation of two pointers |
| `src/Monte_Carlo.m` | Run-by-run simulation: how many runs are needed to resolve the $-1$ |
| `src/Fit_eta.m` | Fit of $\eta$ and $\varphi$ to the experimental data |

## Running the code

Each MATLAB script can be run on its own, from `src/`:

```matlab
State_evolution
Fit_eta
```

## Building the PDF

The document includes the MATLAB scripts as an appendix, so they must be in the same folder as the `.tex` file. From `src/`:

```bash
pdflatex hardy_paradox.tex
pdflatex hardy_paradox.tex
```

## Author

Cesc Barrera Serra, Engineering Physics student at UPC (Barcelona).
