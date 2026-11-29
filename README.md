# PriorIDENT: Three-body demo

[简体中文](./README.zh-CN.md)

Two choices matter when identifying dynamics from noisy observations:
**what goes into the dictionary**, and **how the regression is built**.
This demo changes one choice at a time to show what a Hamiltonian prior
and weak testing each contribute.

## Run

Open this folder in MATLAB R2025a and run:

```matlab
results = run_three_body_demo();
```

The demo generates a perturbed figure-eight trajectory and runs four
configurations at **0%, 1%, 5%, 10%, and 25%** noise. At each level all
four configurations receive the same observation. The noisy cases use
one fixed Gaussian draw (seed `42`) scaled to each level by the
componentwise centered RMS. No external data are required.

The console prints the F1 comparison and highlights coefficient error
at 5% and 25%. The full results go to `output/demo_results.csv`; the
side-by-side Hamiltonian comparison goes to
`output/prior_weak_comparison.csv`.

## What changes between configurations?

**Hamiltonian prior: build a dictionary that ties the equations.**
The no-prior methods use the same 58 scalar candidate functions to fit
each of the 18 state equations separately. The prior-informed methods
instead treat those functions as terms `phi` in a scalar Hamiltonian
and apply `J ∇phi` to build vector-valued dynamics features. Each feature
has one coefficient shared across the state components it generates.
For example, one pair potential produces opposite forces on the two
bodies with a single shared coefficient.

**Weak form: change the regression, not the dictionary.** Strong
form estimates time derivatives directly from the sampled states.
Weak form transfers the time derivative to a smooth test function by
integration by parts. Both use the same regression solver; with the
Hamiltonian dictionary held fixed, comparing `prior/strong` and
`PriorIDENT` shows what weak testing adds.

## Read the results

| Configuration | 0% noise | 1% noise | 5% noise | 10% noise | 25% noise |
|---|---:|---:|---:|---:|---:|
| no-prior/strong | 1.000 | 0.667 | 0.338 | 0.266 | 0.042 |
| no-prior/weak | 1.000 | 0.600 | 0.327 | 0.237 | 0.233 |
| prior/strong | 1.000 | 1.000 | 0.857 | 0.857 | 0.593 |
| PriorIDENT | 1.000 | 1.000 | 1.000 | 0.750 | 0.846 |

**Effect of the prior.** Compare prior vs. no-prior within the
same regression form. In these fixed noisy examples the
Hamiltonian-informed configurations give higher F1 scores. F1 is
measured against the reference support of each representation:
equation features for no-prior and Hamiltonian terms for prior, not
individual terms on a common cross-dictionary support.

**Effect of weak testing.** Compare `prior/strong` with `PriorIDENT`.
At 5%, PriorIDENT recovers the full Hamiltonian support and
`prior/strong` misses terms. At 25%, neither recovers the full support,
but PriorIDENT has higher F1. It also has a smaller relative coefficient
error in both cases, measured in the same Hamiltonian coordinates:

| Noise | prior/strong coefficient error | PriorIDENT coefficient error |
|---|---:|---:|
| 5% | 0.3781 | 0.001472 |
| 25% | 1.347 | 0.2353 |

At 10%, `prior/strong` has higher F1 than PriorIDENT. These are
illustrative fixed-seed results, not averages or a claim that weak form
always improves support recovery.

## Repository layout

| File | Purpose |
|---|---|
| [`run_three_body_demo.m`](./run_three_body_demo.m) | Runs the four configurations at five noise levels and exports the results to CSV. |
| [`buildPaperThreeBodyProblem.m`](./buildPaperThreeBodyProblem.m) | Simulates the reference perturbed figure-eight trajectory and supplies reproducible noisy observations. |
| [`three_body_dictionary.m`](./three_body_dictionary.m) | Builds the scalar candidate features and maps them to vector-valued dynamics for the Hamiltonian-informed configurations. |
| [`three_body_test_window.m`](./three_body_test_window.m) | Chooses the half-width and polynomial degree of the temporal test functions. |
| [`fit_three_body_cases.m`](./fit_three_body_cases.m) | Builds the strong- and weak-form regressions and fits the four configurations to the same observations. |
| [`fitSparseRR.m`](./fitSparseRR.m) | Generates candidate fits with subspace pursuit, trims low-contribution terms, and selects a model using reduction in residual (RR). |
| [`three_body_config.m`](./three_body_config.m) | Defines regression settings and the four configuration names. |
| [`supportMetrics.m`](./supportMetrics.m) | Computes support-recovery metrics and relative coefficient error in the model's own coordinates. |
| [`test_three_body_reproduction.m`](./test_three_body_reproduction.m) | Checks the Hamiltonian mapping, model-selection edge cases, and adaptive test window. |
| `README.md` | Explains how to run the demo and interpret its results. |
| [`.gitignore`](./.gitignore) | Excludes generated outputs and local editor or operating-system files. |

## Method references

- **Weak SINDy — adaptive test-window selection.** In `three_body_test_window.m`, the spectral-cutoff principle from Messenger and Bortz's [*Weak SINDy for Partial Differential Equations*](https://doi.org/10.1016/j.jcp.2021.110525) (2021) guides the choice of temporal test functions.
- **WeakIdent — contribution-based trimming.** In `fitSparseRR.m`, candidate terms with small contributions are removed before refitting, following the trimming idea introduced by Tang et al. in [*WeakIdent*](https://arxiv.org/abs/2211.03134) (2023).
- **GP-IDENT — residual-based model selection.** After trimming and refitting, `fitSparseRR.m` uses the reduction-in-residual (RR) criterion introduced by He et al. in [*GP-IDENT*](https://arxiv.org/abs/2304.05543) (2023) to select among the candidate fits.
