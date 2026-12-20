# Annealed-interactions

Code and results to reproduce the analyses of the manuscript

> A. Megías, V. J. Ontiveros, D. Alonso and J. A. Capitán, **"Inference of Stability Regimes in Natural Ecological Communities"**.

For a stochastic generalized Lotka–Volterra (gLV) model with random, time-varying (annealed) interactions and
environmental noise, the effective single-species process of dynamical mean-field theory is recast as a two-stage
regression. From abundance time series it estimates the mean (μ) and standard deviation (σ_int) of interaction
strengths, the environmental noise (σ_env) and the census interval in units of the growth time (rΔt), which fix the
shape α of the stationary Gamma species abundance distribution and hence the stability phase of the community.

Prerequisites: **R ≥ 4.0** and **Python ≥ 3.8**. All commands below are run from the repository root unless stated
otherwise.

---

## Repository structure

| Folder / file | Description |
| :--- | :--- |
| **`R/`** | `gLV_moments.R` (two-stage estimator with bootstrap), `compute_MWSS.R` (fit quality used to find the core), `packages.R` (installs and loads the R packages). |
| **`analyses/`** | Analysis scripts: estimation for every core size, core determination, estimates per community and Table I, predicted and observed variability, Gamma fits of the SADs, and the analyses of the synthetic communities. |
| **`data/`** | `raw/`: original data; `processed/`: abundance time series (`.RData`, object `data`, censuses × species); `*.R`: scripts that build `processed/` from `raw/` or from the online sources. |
| **`simulations/`** | Simulator of the stochastic gLV model (`simulations_Nspecies_Dynamical_extra_species.py`), its configuration files, and the scripts that generate the synthetic communities of the manuscript. |
| `simulations/output_simulations/` | Simulated time series analyzed in the manuscript: `validation/` (Fig. 2a), `effect_T/` (effect of the number of censuses, SM), `unbounded/` (Fig. S5), `twophases/` (Fig. S6) and `method_figure/` (Fig. S1). The series of the checks of the SM (`validation_z/`, `core_test/`, `finite_S/`, `effect_T_offset/`) are regenerated with fixed seeds and not included. |
| **`output/`** | All the results from which the figures and Table I are drawn (see below). |
| **`notebook/`** | `figures.ipynb`: draws all the figures of the manuscript and the SM from `output/`. `Example_simulation_and_analysis.ipynb`: the whole method on one simulated community. |
| **`figures/`** | Figures written by `notebook/figures.ipynb`. |

### Contents of `output/`

| Path | Produced by | Contents |
| :--- | :--- | :--- |
| `inference/moments_<dataset>.csv` | `analyses/get_moments_loop.R` | Estimates for every core size: row *i* (counting from 0) ↔ *S* = *i* + 3. |
| `inference/replicates_<dataset>.csv.gz` | `analyses/get_moments_loop.R` | 1000 joint bootstrap replicates of the five regression coefficients (β₀, β₁, β₂, c₀, c₁) per *S*; 10⁴ per *S* up to the end of the core in ECNASAP and WG (`analyses/extra_replicates.R`). |
| `cores.csv` | `analyses/core_limits.py` | Core of each dataset (S_lo–S_hi, S_mid), change points, MWSS levels, criterion used and largest NLL jump. |
| `estimates/` | `analyses/estimates.R` | Estimates per *S* (Fig. 3a) and per community with their 68 % intervals (Fig. 2b), and `table_I.tex`. |
| `coefficient_variation/` | `analyses/coefficient_variation.R` | Observed and predicted temporal coefficient of variation (Fig. 3b). |
| `sad/` | `analyses/alpha_gamma_MLE.R` | Maximum-likelihood Gamma fits of the SADs (SM). |
| `validation/` | `analyses/validation.R` | Estimates for the synthetic communities of the two transects (Fig. 2a). |
| `validation_z/` | `analyses/validation_z.R` | Standardised errors of the estimates in synthetic communities (SM). |
| `effect_T/` | `analyses/effect_T.R` | Estimates of α in series simulated with the number of censuses of each dataset (SM). |
| `effect_T_offset/` | `analyses/effect_T_offset.R` | Origin of the offset between simulated and observed α: the ingredients of the sampling added one at a time (SM, Sec. S6.2), and `table_diag.tex`. |
| `finite_S/` | `analyses/finite_S.py` | Per-pair parameters and shape of the SAD of communities of *S* species simulated with them, and compensation of the fluctuations of the dominant species (SM, Sec. S6.1), and `table_finiteS.tex`. |
| `method_figure/` | `analyses/method_figure.R` | Data of the regression schematic (Fig. S1): all the transitions of stage 1 (`stage1_points.csv.gz`), the residual variances of stage 2 with the fitted line and its bootstrap band, and the estimates. |
| `core_test/` | `analyses/core_test.R`, `analyses/core_test.py` | Synthetic test of the core criterion (SM): MWSS(*S*) and NLL(*S*) of 60 communities and the recovered cores. |

**Columns of `moments_<dataset>.csv`.** Because the unit of abundance is arbitrary, the identifiable quantities are
μ, σ²_env/r, rσ²_int and rΔt; estimates are given in units of r = 1. `sigma_env2/r` = σ²_env/r, `mu` = μ,
`sigma_int2` = rσ²_int, `r` = carrying capacity *K* **in the units of the data** (not the growth rate), `beta1` = β₁
(so that rΔt = *K* |β₁|); `e_*` are bootstrap standard errors; `MWSS` is the mean weighted sum of squares used to
find the core; `NLL` is the Gaussian negative log-likelihood per transition of the same fit (without the constant
log 2π/2), whose jumps are the safeguard of the core; `rho1` is the lag-one autocorrelation of Σ̂(t); `frac_c0_zero` and `frac_c1_zero` are the fractions of
bootstrap replicates in which the second-stage intercept or slope is zero.

---

## Installation

### R

```r
source("R/packages.R")   # installs (if needed) and loads matrixStats, tidyverse, rgbif, readxl and httr
```

Only `matrixStats` is needed for the estimation and the analyses; `tidyverse`, `rgbif`, `readxl` and `httr` are used
by the scripts in `data/` that prepare the datasets. `parallel` (used to run the analyses of synthetic communities on
several cores) comes with R; on Windows those analyses run on one core.

### Python

```bash
pip install numpy scipy pandas pyyaml matplotlib ruptures pyreadr jupyter
```

| Package | Used by |
| :--- | :--- |
| `numpy`, `pyyaml` | simulator |
| `pandas`, `ruptures` | core determination (`analyses/core_limits.py`) |
| `scipy`, `matplotlib`, `jupyter` | notebooks |
| `pyreadr` | reading the `.RData` files from Python (Fig. 1 and the SAD figure in `figures.ipynb`; optional column of `cores.csv`) |

`figures.ipynb` uses LaTeX for the text of the figures if a LaTeX installation is found, and matplotlib's mathtext
otherwise.

---

## Reproducing the results

The results of every step are included in `output/`, so the figures can be drawn directly with
`notebook/figures.ipynb`. To recompute them, run the steps in this order.

### 1. Natural communities

```bash
Rscript analyses/get_moments_loop.R        # estimator for every S of the 8 datasets (several hours)
python  analyses/core_limits.py            # cores -> output/cores.csv
Rscript analyses/extra_replicates.R        # 10^4 saved replicates per S in the cores of ECNASAP and WG (5 min)
Rscript analyses/estimates.R               # estimates, intervals and Table I
Rscript analyses/coefficient_variation.R   # observed and predicted CV
Rscript analyses/alpha_gamma_MLE.R         # Gamma fits of the SADs
```

`analyses/get_moments.R` runs the estimator for some datasets only, e.g. `Rscript analyses/get_moments.R LZ_zoo
portal_rodents`. The estimator uses 10⁴ bootstrap resamples of the log-changes (first stage) and 10⁶ of the censuses
(second stage) for each *S*, with `set.seed(123)` set once per dataset. In ECNASAP and WG more than 99 % of the replicates have σ_int = 0, so the upper ends of the
intervals of σ_int and ζ₂ depend on the few replicates with σ_int > 0; `analyses/extra_replicates.R` saves 10⁴
replicates per *S* in their cores (same seed: the estimates and the first 1000 replicates do not change).

**Core.** Species are ranked by mean abundance and the model is fitted to the *S* most abundant ones for every *S*.
log MWSS(*S*) is approximated by three constant levels (optimal segmentation with ℓ₁ cost, `ruptures.Dynp`, segments
of at least 3 values of *S*); the core is the middle segment. A change point is the first *S* of the next regime, so
it is not part of the core. Safeguard: if adding one species raises the NLL by more than τ = 1 nat (that species
alone multiplies the residual variance of the community by more than e²), the core ends at the previous species and
its start is the change point of a two-level segmentation of log MWSS up to there. In the eight datasets the
largest jump is 0.40 nats (BCI, *S* = 7), so their cores are those of the three regimes. The MWSS is normalised by
the variance that the second stage fits to the species included: with independent noises, as in the model,
MWSS ≈ 1 for every *S*, and MWSS − 1 is the ratio of the variance common to all the species in a census
(synchronous fluctuations) to the species' own variance. `moments_<dataset>.csv` computed before `R/gLV_moments.R`
returned the NLL can be completed, without repeating the bootstrap, with `Rscript analyses/add_nll.R`.

### 2. Synthetic communities

```bash
# Validation (Fig. 2a): 9 points x 100 communities, S = 200, T = 200
cd simulations && python validation_design.py && cd ..
Rscript analyses/validation.R [number of cores]

# Standardised errors (SM): 2 cases x 1000 communities, S = 50 (about 460 MB of series, not included)
python simulations/validation_z_design.py
Rscript analyses/validation_z.R [number of cores]

# Effect of the number of censuses (SM); uses output/estimates/
Rscript analyses/effect_T.R design
python  simulations/effect_T_design.py
Rscript analyses/effect_T.R analyse [number of cores]

# Origin of the offset of the effect of T (SM, Sec. S6.2): ideal sampling, then the actual census interval, the
# detection limit and the actual T, 100 communities per step; uses the design of the effect of T and its results.
# The run step calls the simulator (environment variable PYTHON, or python3/python in the PATH) and deletes the
# series after analysing them (about 15 min with 2 cores)
Rscript analyses/effect_T_offset.R design
Rscript analyses/effect_T_offset.R run [number of cores] [keep]

# Effective parameters with finite S (SM, Sec. S6.1): 10 communities x 3000 censuses per dataset with the per-pair
# parameters, with the interaction noise of each species and with the noise averaged over species (about 95 MB of
# series, not included; 2 min); uses output/estimates/ and output/cores.csv
cd simulations && python finite_S_design.py && cd ..
python  analyses/finite_S.py

# Synthetic test of the core criterion (SM): 3 cases (common noise s2c = 0, 0.05, 0.10) x 20 communities,
# S = 50 + 20 extra species drawn from a Gamma distribution at each census
# (series regenerated in a few seconds, not included)
cd simulations && python core_test_design.py && cd ..
Rscript analyses/core_test.R [number of cores]
python  analyses/core_test.py

# Unbounded trajectory (Fig. S5; drawn by figures.ipynb)
cd simulations && python simulations_Nspecies_Dynamical_extra_species.py config_unbounded.yaml && cd ..

# The two ecological phases (Fig. S6): one community of S = 50 species in each phase (drawn by figures.ipynb)
cd simulations && python twophases_design.py && cd ..

# Regression schematic (Fig. S1): S = 50, sigma2_int = 1, 1001 censuses (drawn by figures.ipynb)
python simulations/simulations_Nspecies_Dynamical_extra_species.py simulations/config_method_figure.yaml
Rscript analyses/method_figure.R
```

All simulations use fixed seeds, so they regenerate the same series.

### 3. Figures

Open `notebook/figures.ipynb` and run all the cells: Figs. 1–3 of the manuscript, the SM figures and Table I.

---

## Simulator

`simulations/simulations_Nspecies_Dynamical_extra_species.py` integrates the stochastic gLV model with annealed
interactions (Stratonovich) for `Nspecies` interacting species plus `Nextra` non-interacting ("extra") species,
whose abundances are drawn independently from a Gamma distribution at each census. The scheme is Heun in log *x*,
vectorized over realizations and species, with the interaction sums excluding the species itself. From
`simulations/`:

```bash
python simulations_Nspecies_Dynamical_extra_species.py config_Nspecies_Dynamical.yaml
```

Output: one file per realization, `Sim_<i>_Temp_<σ²_env>_mu_<μ>_sigma_<σ_int>_N_<S>_extra_<Nextra>.txt.gz`, with one
row per census and columns time, the `Nspecies` abundances and the `Nextra` extra abundances.

**Finite S.** Because the interaction sums exclude the species itself, the estimator returns the effective
parameters μ/κ and σ_int √(1 − 1/S)/κ, with κ = 1 + μ/S (SM). To simulate a community whose estimates are
(μ̂, σ̂_int), use μ = μ̂ κ′ and σ_int = σ̂_int κ′/√(1 − 1/S), with κ′ = 1/(1 − μ̂/S).

### Configuration (`config_Nspecies_Dynamical.yaml`)

| Parameter | Default | Meaning |
| :--- | :--- | :--- |
| `path` | `output_simulations` | Output directory. |
| `dt` | `0.02` | Integration time step. |
| `Nspecies` | `50` | Number of interacting species *S*. |
| `Nextra` | `20` | Number of non-interacting extra species. |
| `x0` | `stationary` | Initial condition: `stationary` (stationary Gamma SAD of the mean-field theory, followed by a burn-in), a number (the same for every species) or a list of `Nspecies` values. |
| `burn_in` | `auto` | Time integrated before the first census: `auto` is 5/*M* with the stationary start and 0 otherwise. |
| `seed` | `123` | Seed of the random number generator (remove it for a random seed). |
| `r` | `1.0` | Growth rate (shared across species). |
| `mu` | `-2.` | μ: *S* times the mean of the interaction coefficients. |
| `sigma2_int` | `0.01` | σ²_int: *S* times the variance of the interaction coefficients. |
| `sigma2_env` | `0.1` | Environmental noise intensity σ²_env (one value or a list). |
| `Nreal` | `1` | Number of independent realizations. |
| `Nprint` | `1` | Integration steps between censuses (census interval = `Nprint` × `dt`). |
| `Nsteps` | `1000` | Number of census intervals (`Nsteps` + 1 censuses). |
| `mu_extra` | `1.e-3` | Mean abundance of the extra species. |
| `sigma2_extra` | `1.e-4` | Variance of the abundance of the extra species. |
| `fmt` | `%.18e` | Number format of the output files. |
| `sigma2_common` | `0` | Variance per unit time of a noise common to the `Nspecies` interacting species (Itô in *x*, as the environmental noise); 0 is the model. For the synthetic test of the core criterion. |
| `interaction_noise` | `species` | `mean`: every interacting species receives, at all times, the interaction noise averaged over species in the stationary state of the community of *S* species, σ²_int (1 − 1/*S*) Σ_S, as in the effective process of one species; `species` is the model. For the check of the effective parameters with finite *S* (`analyses/finite_S.py`). |

---

## Example notebook

`notebook/Example_simulation_and_analysis.ipynb` simulates one community (*S* = 50 interacting plus 20 extra
species), plots its time series and SAD, runs the estimator for every *S*
(`analyses/get_moments_simulation.R`, called through `Rscript`), determines the core with the same criterion as for
the data, and compares the estimates with the true and effective values. `Rscript` is looked for in the `PATH`, in
`R_HOME` and, on Windows, in `C:\Program Files\R`; otherwise set the environment variable `RSCRIPT` to its full path.
With the bootstrap of the manuscript the estimation takes 2–3 h; `QUICK = True` (10³ and 10⁵ resamples) takes about
15 min.

---

## Data

The datasets and their sources are described in the manuscript (End Matter D): Barro Colorado Island (BCI, `bci`),
Lake Zürich zooplankton (LZ, `LZ_zoo`), Lake Müggelsee zooplankton and phytoplankton (LMz, `Muggelsee_zoo`; LMp,
`Muggelsee_phyto`), ECNASAP groundfish (`ecnasap`), Portal Project rodents (PP, `portal_rodents`), women gut
microbiota (WG, `women_gut`) and North American Breeding Bird Survey, West Virginia (NABBS, `WVirginia`).
