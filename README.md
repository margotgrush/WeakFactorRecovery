# WeakFactorRecovery

This repository contains the R code accompanying the article:

M. Grushanina (2026). *Weak Factor Recovery in Sparse Bayesian Factor Models under Exchangeable Shrinkage Process Priors.* [arXiv:2610.40491](https://arxiv.org/abs/2610.40491).

## Repository structure

```text
WeakFactorRecovery/
├── README.md
├── esp_factor_mcmc.R     # Gibbs sampler
├── run_simulations.R    # Simulation study
├── report_simulations.R # Tables and figures
└── output/
    ├── 10k/
    │   ├── plots/
    │   ├── tables/
    │   └── results/
    └── 30k/
        ├── plots/
        ├── tables/
        └── results/
```

## Quick start

Clone or download the repository and set the R working directory to its root. Install the required R packages:

```r
install.packages(c("dplyr", "tibble", "clue", "posterior",
                   "tidyr", "ggplot2", "patchwork", "knitr"))
```

### Reproducing the simulation study

For the 10,000 iteration simulations accompanying the arXiv preprint:

```r
Sys.setenv(ESP_MCMC_VERSION = "10k")
source("run_simulations.R")
source("report_simulations.R")
```

For the additional simulations with longer MCMC chains:

```r
Sys.setenv(ESP_MCMC_VERSION = "30k")
source("run_simulations.R")
source("report_simulations.R")
```

The default is `10k`. Both versions use the same simulation design, hyperparameters and random seeds.

| MCMC setting | 10K | 30K |
|---|---:|---:|
| Independent chains | 4 | 4 |
| Iterations per chain | 10,000 | 30,000 |
| Burn-in per chain | 5,000 | 10,000 |
| Thinning | 5 | 5 |
| Retained draws per chain | 1,000 | 4,000 |

### Reproducing the tables and figures only

The simulation results are included in the repository. To regenerate the tables and figures without rerunning MCMC:

```r
Sys.setenv(ESP_MCMC_VERSION = "10k") # or "30k"
source("report_simulations.R")
```

## Key methods implemented

- Bayesian Gaussian factor analysis under the exchangeable shrinkage process (ESP) prior, with global, factor-specific and local loading shrinkage.
- Partially collapsed Gibbs sampling, integrating out the factor-specific variance and inclusion probability when updating factor activation indicators.
- Closed form conditional activation odds based on standardized loading energy and numerical computation of activation thresholds.
- Posterior inference on the number of active factors, matching of estimated and true loading vectors, and assessment of weak factor recovery.
- MCMC convergence diagnostics based on R-hat and effective sample sizes.

## Simulation design and data requirements

The simulation study investigates the effects of signal strength, sparsity, ambient dimension and truncation level on weak factor recovery. Each configuration uses 20 independently generated datasets with 200 observations. The four simulation sweeps share a common baseline configuration.

All simulated data are generated within `run_simulations.R`; no external datasets are required.

The sampler in `esp_factor_mcmc.R` can also be used independently with a numeric data matrix `Y` (observations in rows and variables in columns) and a truncation level `H` between 1 and `min(nrow(Y), ncol(Y))`.

## Simulation outputs

Each of `output/10k/` and `output/30k/` contains three subdirectories:

- `results/replication_results.csv`: replication-level posterior summaries.
- `results/convergence_diagnostics.csv`: convergence diagnostics for individual fits.
- `results/design_manifest.csv`: simulation and MCMC settings.
- `results/dimension_truth_design.csv` and `results/sparsity_truth_design.csv`: details of the generating loading matrices.
- `results/simulation_summary.csv` and `results/guardrail_summary.csv`: aggregated simulation results.
- `tables/`: `simulation_table_full.csv` and LaTeX tables containing numerical summaries.
- `plots/`: `figure_main_activation`, `figure_energy_threshold` and `figure_loading_recovery`: figures in PDF and PNG formats.

Full simulation runs can require substantial computation and memory. The runner creates per-fit checkpoints, allowing interrupted runs to resume. Do not reuse checkpoints after changing the simulation or MCMC settings. Fits failing convergence thresholds are flagged rather than discarded.

## Citation

If you use this code in your research, please cite the accompanying paper:

```bibtex
@article{grushanina2026weak,
  author  = {Grushanina, Margarita},
  title   = {Weak Factor Recovery in Sparse Bayesian Factor Models under
             Exchangeable Shrinkage Process Priors},
  journal = {arXiv preprint arXiv:2610.40491},
  year    = {2026},
  url     = {https://arxiv.org/abs/2610.40491}
}
```

## Acknowledgments

OpenAI's ChatGPT (GPT-6.2) was used to assist with code restructuring, repository organisation and documentation. The statistical methodology and original implementation were developed by the author.
