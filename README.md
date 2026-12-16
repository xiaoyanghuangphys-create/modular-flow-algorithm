# Finite-time modular flow in the Newsom–Levin chain

## When does spatial decomposition pay?

[Modular resource report](report/modular_resource_benchmark.md) · [Figure 3 (PDF)](figures/modular_resources/fig3_modular_resources.pdf) · [Data](data/modular_resources/) · [Oracle model and proofs](report/resource_model.md)

For coherent tolerance $10^{-3}$ and modular time $T=N$, spatial decomposition first reduced the purification-query proxy at **53 sites for filling 0.1 and 177 sites for 0.01** using [measured patch errors](report/refined_measured.md). The more conservative [CMI inequality](report/refined_cmi.md) gave **69 and 241 sites**. The measured search tests all widths near onset and refines a finite grid of step counts. The CMI search covers every integer step count for the nominal proxy.

At zero filling neither budget passed on the main grid through 1,024 sites. In a [3,200-site two-slab test](report/modular_resource_benchmark.md#extending-the-widest-two-slab-family), the measured budget passed for $T=1$ and failed for $T=N$. These estimates compare two Lim–Kim implementations using the same global purification oracle. Absolute costs remain enormous. A separate [compiler with known covariances](report/schedule_checks.md) can strongly favor global evolution.

![Global and decomposed modular simulation costs versus system size](figures/modular_resources/fig3_modular_resources.png)

Run `make resource-test` for quick checks, `make resource-audit` to verify the tables, `make resource-refine` for the refined scans, `make resources` for the full calculation and `make resource-figures` to redraw all six resource figure pairs from committed data.

## Single-cut modular flow

[Read the research report](report/newsom_levin_benchmark.md) · [Figure 2 (PDF)](figures/newsom_levin/fig2_time.pdf) · [Raw measurements](data/newsom_levin/flow.csv)

A single spatial patch replaces the modular flow on three consecutive intervals by the product of the two overlapping marginal flows and the inverse buffer flow. This benchmark measures the coherent error on a purification of the infinite-chain marginal, keeping its normalization phase. Both states come from the same local gain/loss channel.

![Finite Markov length and critical modular patch errors against modular time](figures/newsom_levin/fig2_time.png)

- **Positive initial filling.** For three equal intervals and fixed nonzero modular time, the error decay length is twice the CMI decay length. The report derives both exponential rates and tests them against measurements. [Model-specific proof](report/modular_length.md)
- **Dark mode.** At zero initial filling, equal-interval CMI falls as the inverse square of buffer width. The measured modular error falls approximately as its inverse first power. At dissipative time 1, modular time 0.2 and width 512, the error divided by the square root of CMI is 0.24952. Fixing both endpoints at one site instead gives a fitted error exponent of 2.499.
- **Theorem comparison.** All 1,920 resolved error measurements satisfy the supplied finite-time theorem. On three sites at initial filling 0.1 and modular time 0.05, direct Fock-space evolution gives 0.004141. The candidate dimension-free scale is 0.003079 and the theorem bound is 0.018213. [Measurements and bounds](data/newsom_levin/ratios.csv)

## Reproduction

The recorded run used CPython 3.9.6 on Apple Silicon with single-threaded BLAS. The dependency file pins the versions used, including mpmath for independent 70-decimal validation. From a checkout, create the environment and run the smoke test with

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make smoke
```

Run **`make reproduce`** to regenerate the raw sweeps, fitted parameters, all six PDF/PNG figure pairs, and the independent reference calculations. `make figures` rebuilds the plots and fits from the committed measurements. `make validate` runs the smoke tests, 70-decimal comparisons, original depth-two channel, weak-dissipation limit and continuum short-time diagnostic. Use `make PYTHON=/path/to/python reproduce` to select an interpreter. Files are written under this checkout. Timings, last-place roundoff and PDF timestamps can vary across platforms.

## Single-cut data and methods

| Artifact | Contents |
|---|---|
| [Sweep configuration](data/newsom_levin/sweep_config.json) | Physical parameters, modular times, measured widths and runtime versions. The linked [sampling function](scripts/run_benchmark.py) defines which combinations are evaluated. |
| [Finite-time errors](data/newsom_levin/flow.csv) | 2,024 rows through 1,536 sites. Includes the Wick slope, overlap phase and log modulus, occupation minimum, precision guard, resolution flag, setup cost and evaluation time. |
| [CMI integral](data/newsom_levin/cmi_integral.csv) and [entropy differences](data/newsom_levin/entropy.csv) | Independent calculations on infinite Toeplitz marginals. The integral avoids subtraction of extensive entropies. Its flag combines quadrature consistency and a numerical underflow guard. |
| [Fits](data/newsom_levin/fits.csv), [ratio fits](data/newsom_levin/ratio_fits.csv) and [local slopes](data/newsom_levin/local_slopes.csv) | Deterministic fits with windows, models and residuals. Shared-geometry length fits use the same resolved widths for both observables. |
| [Source audit and analytic appendix](report/literature.md) | Source versions, channel derivation, one- and two-sided geometries, entropy asymptotics, modular hopping and continuum short-time prediction. |
| [Independent precision checks](data/newsom_levin/high_precision.csv) and [depth-two comparison](data/newsom_levin/finite_depth.csv) | Direct high-precision determinants and entropies, and a second local channel preparation. |
| [Weak-dissipation limit](report/weak_dissipation.md) | Controlled reduction at fixed width and numerical sine-transform calculation through 3,072 sites. |

The supplied 1 December 2026 modular HHKL research note is cited by title, date and equation in the report. All definitions and formulas needed to run the benchmark are included here.
