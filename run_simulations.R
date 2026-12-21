
###############################################################################
# FINAL ESP SIMULATION STUDY
#
# Weak Factor Recovery in Sparse Bayesian Factor Models under
# Exchangeable Shrinkage Priors
#
# This script RUNS the MCMC simulations and writes replication-level results.
# It does NOT make the final paper tables/figures; use:
#     report_simulations.R
# afterwards.
#
# Required in the same working directory:
#     esp_factor_mcmc.R
#
# Final design:
#   Baseline: N=200, p=100, H0+=5, H=10
#   strengths = (1.50, 1.25, 1.00, 0.50, 0.35)
#   support fraction = 0.20
#   overlap fraction = 0.40
#   Xi0 = I_p
#   R = 20 independent datasets
#
# Sweeps:
#   1. Signal:   c5 = 0, .20, .25, .30, .35, .40, .50
#   2. Sparsity: rho5 = .05, .10, .20, .30, .40
#                true raw energy ||lambda_05||^2 fixed at baseline
#   3. Dimension: p = 50, 100, 200, 400, support fraction fixed .20
#   4. Truncation: H = 6, 8, 10, 15, 20, 30
#
# Baseline fits are reused across the four sweeps.
#
# Run:
#   source("run_simulations.R")
###############################################################################

rm(list = ls())

source("esp_factor_mcmc.R")

## ---- packages ----------------------------------------------------------------
required_pkgs <- c("dplyr", "tibble", "clue", "posterior")

missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs) > 0L) {
  stop(
    "Install these packages first: ",
    paste(missing_pkgs, collapse = ", ")
  )
}

library(dplyr)
library(tibble)
library(clue)
library(posterior)

## =============================================================================
## 1. OUTPUT DIRECTORIES
## =============================================================================

mcmc_version <- Sys.getenv("ESP_MCMC_VERSION", "10k")
if (!mcmc_version %in% c("10k", "30k")) stop("ESP_MCMC_VERSION must be 10k or 30k.")
out_dir <- file.path("output", mcmc_version)
results_dir <- file.path(out_dir, "results")
checkpoint_dir <- file.path(out_dir, "checkpoints")

dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(checkpoint_dir, showWarnings = FALSE, recursive = TRUE)

## =============================================================================
## 2. FINAL DESIGN AND MCMC SETTINGS
## =============================================================================

N <- 200L
H_true <- 5L

p_baseline <- 100L
H_baseline <- 10L

support_fraction_baseline <- 0.20
overlap_fraction <- 0.40

strengths_baseline <- c(
  1.50,
  1.25,
  1.00,
  0.50,
  0.35
)

names(strengths_baseline) <- paste0("c", 1:5)

c5_baseline <- 0.35

signal_grid <- c(
  0,
  0.20,
  0.25,
  0.30,
  0.35,
  0.40,
  0.50
)

rho5_grid <- c(
  0.05,
  0.10,
  0.20,
  0.30,
  0.40
)

p_grid <- c(
  50L,
  100L,
  200L,
  400L
)

H_grid <- c(
  6L,
  8L,
  10L,
  15L,
  20L,
  30L
)

R <- 20L

# Hyperparameters.
# Element-wise loading shrinkage is now set to the requested
# (a_phi, c_phi, d_phi) = (1.5, 1.5, 1) specification.
hyper <- default_esp_hyper()

# MCMC settings for the selected simulation version.
n_chains <- 4L
n_iter <- if (mcmc_version == "10k") 10000L else 30000L
burn <- if (mcmc_version == "10k") 5000L else 10000L
thin <- 5L

# Convergence thresholds. Diagnostics are computed for label-invariant/global
# quantities: alpha, kappa, H+, and, when factor 5 is present, matched gamma_5
# and standardized energy S_5.
rhat_threshold <- 1.01
ess_bulk_threshold <- 400
ess_tail_threshold <- 400

# Run independent chains in parallel on macOS/Linux. On Windows the code
# automatically falls back to sequential chains.
parallel_chains <- TRUE
detected_cores <- parallel::detectCores(logical = FALSE)
if (is.na(detected_cores)) detected_cores <- 1L
n_cores <- min(n_chains, max(1L, detected_cores - 1L))

# Reproducibility.
truth_seed <- 20261006L
rep_seed0 <- 120000L
mcmc_seed0 <- 220000L

cat("\n============================================================\n")
cat("FINAL ESP SIMULATION STUDY\n")
cat("============================================================\n")
cat("Replications R =", R, "\n")
cat("MCMC =", n_chains, "chains x", n_iter, "iterations;", burn,
    "burn-in; thin =", thin, "\n")
cat("Convergence thresholds: Rhat <=", rhat_threshold,
    "; bulk ESS >=", ess_bulk_threshold,
    "; tail ESS >=", ess_tail_threshold, "\n")
cat("Baseline strengths =", paste(strengths_baseline, collapse = ", "), "\n")
cat("\nHyperparameters:\n")
print(hyper)

## =============================================================================
## 3. SPARSE LOADING TEMPLATE
## =============================================================================
#
# Baseline construction:
#   m = rho p active variables in every factor;
#   a common block of round(overlap_fraction*m) variables is shared by all
#   factors;
#   the remaining variables are factor-specific.
#
# This reproduces the baseline support construction used in calibration.

make_loading_template <- function(
    p,
    H_true = 5L,
    support_fraction = 0.20,
    overlap_fraction = 0.40,
    seed = 1L,
    abs_loading_min = 0.8,
    abs_loading_max = 1.2) {

  set.seed(seed)

  m <- as.integer(round(p * support_fraction))
  m_overlap <- as.integer(round(m * overlap_fraction))
  m_unique <- m - m_overlap

  required_variables <- m_overlap + H_true * m_unique

  if (required_variables > p) {
    stop(
      "Support construction requires ", required_variables,
      " variables but p = ", p, "."
    )
  }

  idx <- sample.int(
    p,
    size = required_variables,
    replace = FALSE
  )

  common <- idx[seq_len(m_overlap)]
  cursor <- m_overlap

  unique_supports <- vector("list", H_true)
  supports <- vector("list", H_true)

  for (h in seq_len(H_true)) {

    unique_h <- idx[
      (cursor + 1L):(cursor + m_unique)
    ]

    cursor <- cursor + m_unique

    unique_supports[[h]] <- sort(unique_h)
    supports[[h]] <- sort(c(common, unique_h))
  }

  L_template <- matrix(
    0,
    nrow = p,
    ncol = H_true
  )

  for (h in seq_len(H_true)) {

    active <- supports[[h]]

    magnitudes <- runif(
      length(active),
      min = abs_loading_min,
      max = abs_loading_max
    )

    signs <- sample(
      c(-1, 1),
      size = length(active),
      replace = TRUE
    )

    L_template[active, h] <- signs * magnitudes
  }

  colnames(L_template) <- paste0("factor_", seq_len(H_true))

  list(
    Lambda_template = L_template,
    supports = supports,
    common = sort(common),
    unique_supports = unique_supports,
    m = m,
    m_overlap = m_overlap
  )
}

baseline_template <- make_loading_template(
  p = p_baseline,
  H_true = H_true,
  support_fraction = support_fraction_baseline,
  overlap_fraction = overlap_fraction,
  seed = truth_seed
)

make_scaled_loadings <- function(template, strengths) {

  sweep(
    template$Lambda_template,
    MARGIN = 2,
    STATS = strengths,
    FUN = "*"
  )
}

Lambda0_baseline <- make_scaled_loadings(
  baseline_template,
  strengths_baseline
)

baseline_E5 <- sum(
  Lambda0_baseline[, 5]^2
)

cat("\nBaseline true raw fifth-factor energy ||lambda_05||^2 =",
    baseline_E5, "\n")

## =============================================================================
## 4. SIGNAL-STRENGTH TRUE LOADING MATRICES
## =============================================================================
#
# Factors 1--4 are IDENTICAL for every c5.
# Factor 5 has the identical support and loading pattern; only its multiplier
# c5 changes.

make_signal_loadings <- function(c5) {

  strengths <- strengths_baseline
  strengths[5] <- c5

  make_scaled_loadings(
    baseline_template,
    strengths
  )
}

signal_loadings <- lapply(
  signal_grid,
  make_signal_loadings
)

names(signal_loadings) <- as.character(signal_grid)

## =============================================================================
## 5. SPARSITY SWEEP AT FIXED TRUE RAW LOADING ENERGY
## =============================================================================
#
# Factors 1--4 are EXACTLY the baseline columns and never change.
#
# Only factor 5 changes support.
#
# We preserve an overlap fraction of approximately 0.40 for factor 5 in the
# following operational sense: 40% of its support is selected from variables
# already used by factors 1--4, and the remaining 60% from variables not used
# by factors 1--4.
#
# The rho5=0.20 configuration reproduces the baseline fifth-factor support
# exactly. A deterministic master ordering is used so support changes are
# controlled rather than regenerated randomly for every rho5.
#
# After choosing the support, the fifth loading vector is rescaled to satisfy
# exactly:
#
#       ||lambda_05(rho5)||^2 = ||lambda_05(baseline)||^2.
#
# Thus raw aggregate signal is fixed; posterior S5 is NOT forced to be fixed.

make_sparsity_design <- function(
    template,
    rho_grid,
    baseline_lambda5,
    overlap_fraction = 0.40,
    seed = 20261007L) {

  p <- nrow(template$Lambda_template)

  supports14_union <- sort(
    unique(
      unlist(template$supports[1:4])
    )
  )

  common <- template$common

  baseline_support5 <- template$supports[[5]]

  baseline_unique5 <- setdiff(
    baseline_support5,
    supports14_union
  )

  extra_overlap_candidates <- setdiff(
    supports14_union,
    common
  )

  extra_unique_candidates <- setdiff(
    seq_len(p),
    c(
      supports14_union,
      baseline_unique5
    )
  )

  set.seed(seed)

  extra_overlap_candidates <- sample(
    extra_overlap_candidates,
    length(extra_overlap_candidates),
    replace = FALSE
  )

  extra_unique_candidates <- sample(
    extra_unique_candidates,
    length(extra_unique_candidates),
    replace = FALSE
  )

  # First elements reproduce the baseline support exactly at rho5=0.20.
  overlap_order <- c(
    common,
    extra_overlap_candidates
  )

  unique_order <- c(
    baseline_unique5,
    extra_unique_candidates
  )

  # Master values:
  # preserve the original baseline factor-5 template values wherever available;
  # generate deterministic values only for newly introduced support positions.
  master <- template$Lambda_template[, 5]

  new_candidates <- setdiff(
    unique(c(overlap_order, unique_order)),
    baseline_support5
  )

  if (length(new_candidates) > 0L) {

    set.seed(seed + 1L)

    new_magnitudes <- runif(
      length(new_candidates),
      min = 0.8,
      max = 1.2
    )

    new_signs <- sample(
      c(-1, 1),
      size = length(new_candidates),
      replace = TRUE
    )

    master[new_candidates] <- new_signs * new_magnitudes
  }

  target_energy <- sum(
    baseline_lambda5^2
  )

  designs <- vector(
    "list",
    length(rho_grid)
  )

  truth_table <- vector(
    "list",
    length(rho_grid)
  )

  for (j in seq_along(rho_grid)) {

    rho <- rho_grid[j]

    m5 <- as.integer(
      round(rho * p)
    )

    m_overlap5 <- as.integer(
      round(overlap_fraction * m5)
    )

    m_unique5 <- m5 - m_overlap5

    if (
      m_overlap5 > length(overlap_order) ||
      m_unique5 > length(unique_order)
    ) {
      stop(
        "Not enough candidate variables to construct rho5 = ",
        rho
      )
    }

    support5 <- c(
      overlap_order[
        seq_len(m_overlap5)
      ],
      unique_order[
        seq_len(m_unique5)
      ]
    )

    support5 <- sort(
      unique(support5)
    )

    if (length(support5) != m5) {
      stop(
        "Internal support-construction error for rho5 = ",
        rho
      )
    }

    lambda5_unscaled <- numeric(p)

    lambda5_unscaled[support5] <-
      master[support5]

    current_energy <- sum(
      lambda5_unscaled^2
    )

    if (current_energy <= 0) {
      stop("Non-positive factor-5 energy.")
    }

    energy_scale <- sqrt(
      target_energy /
        current_energy
    )

    lambda5 <- lambda5_unscaled *
      energy_scale

    Lambda0 <- Lambda0_baseline
    Lambda0[, 5] <- lambda5

    actual_overlap <- mean(
      support5 %in%
        supports14_union
    )

    designs[[j]] <- list(
      Lambda0 = Lambda0,
      support5 = support5,
      rho5 = rho,
      m5 = m5,
      energy_scale = energy_scale,
      actual_overlap = actual_overlap
    )

    truth_table[[j]] <- tibble(
      rho5 = rho,
      m5 = m5,
      actual_overlap_fraction =
        actual_overlap,
      true_raw_energy =
        sum(lambda5^2),
      energy_scale =
        energy_scale
    )
  }

  list(
    designs = designs,
    truth_table = bind_rows(truth_table)
  )
}

sparsity_design <- make_sparsity_design(
  template = baseline_template,
  rho_grid = rho5_grid,
  baseline_lambda5 =
    Lambda0_baseline[, 5],
  overlap_fraction =
    overlap_fraction,
  seed = truth_seed + 100L
)

names(
  sparsity_design$designs
) <- as.character(rho5_grid)

write.csv(
  sparsity_design$truth_table,
  file.path(
    results_dir,
    "sparsity_truth_design.csv"
  ),
  row.names = FALSE
)

# Confirm that rho5=.20 is exactly the baseline factor 5 up to numerical error.
rho_baseline_index <- which(
  abs(rho5_grid - 0.20) < 1e-12
)

if (
  max(
    abs(
      sparsity_design$designs[[rho_baseline_index]]$Lambda0 -
        Lambda0_baseline
    )
  ) > 1e-10
) {
  stop(
    "rho5=0.20 sparsity configuration does not reproduce baseline."
  )
}

## =============================================================================
## 6. DIMENSION SWEEP TRUE LOADING MATRICES
## =============================================================================
#
# The same generating mechanism, support fraction, overlap fraction, and
# strengths are retained as p changes.
#
# The p=100 setting is EXACTLY the baseline template.
# Other dimensions have deterministic templates generated once and then reused
# across all R replications.

dimension_templates <- vector(
  "list",
  length(p_grid)
)

dimension_loadings <- vector(
  "list",
  length(p_grid)
)

names(dimension_templates) <-
  as.character(p_grid)

names(dimension_loadings) <-
  as.character(p_grid)

for (j in seq_along(p_grid)) {

  p_now <- p_grid[j]

  if (p_now == p_baseline) {

    template_now <- baseline_template

  } else {

    template_now <- make_loading_template(
      p = p_now,
      H_true = H_true,
      support_fraction =
        support_fraction_baseline,
      overlap_fraction =
        overlap_fraction,
      seed = truth_seed + p_now
    )
  }

  dimension_templates[[j]] <-
    template_now

  dimension_loadings[[j]] <-
    make_scaled_loadings(
      template_now,
      strengths_baseline
    )
}

# Confirm p=100 is exactly baseline.
p100_index <- which(
  p_grid == p_baseline
)

if (
  max(
    abs(
      dimension_loadings[[p100_index]] -
        Lambda0_baseline
    )
  ) > 1e-12
) {
  stop(
    "p=100 dimension configuration does not reproduce baseline."
  )
}

dimension_truth <- bind_rows(
  lapply(
    seq_along(p_grid),
    function(j) {

      p_now <- p_grid[j]
      tpl <- dimension_templates[[j]]
      L0 <- dimension_loadings[[j]]

      tibble(
        p = p_now,
        support_size =
          tpl$m,
        support_fraction =
          tpl$m / p_now,
        overlap_size =
          tpl$m_overlap,
        true_raw_energy_5 =
          sum(L0[, 5]^2)
      )
    }
  )
)

write.csv(
  dimension_truth,
  file.path(
    results_dir,
    "dimension_truth_design.csv"
  ),
  row.names = FALSE
)

## =============================================================================
## 7. PAIRED LATENT SCORES AND NOISE
## =============================================================================
#
# For each replication:
#   - one N x 5 matrix F0 is generated and reused in every sweep;
#   - one N x max(p_grid) noise matrix is generated;
#   - a p-dimensional experiment uses its first p columns.
#
# Hence all p=100 experiments in the same replication use EXACTLY the same
# scores and noise. The dimension sweep also shares the same F0 and nested noise.

p_max <- max(p_grid)

generate_replication_components <- function(rep_id) {

  set.seed(
    rep_seed0 + rep_id
  )

  F0 <- matrix(
    rnorm(N * H_true),
    nrow = N,
    ncol = H_true
  )

  Emax <- matrix(
    rnorm(N * p_max),
    nrow = N,
    ncol = p_max
  )

  list(
    F0 = F0,
    Emax = Emax
  )
}

generate_Y <- function(
    components,
    Lambda0) {

  p_now <- nrow(Lambda0)

  components$F0 %*%
    t(Lambda0) +
    components$Emax[
      ,
      seq_len(p_now),
      drop = FALSE
    ]
}

## =============================================================================
## 8. FACTOR MATCHING
## =============================================================================

abs_cor_matrix <- function(
    Lambda_true,
    Lambda_draw) {

  Ht <- ncol(Lambda_true)
  Hf <- ncol(Lambda_draw)

  C <- matrix(
    0,
    nrow = Ht,
    ncol = Hf
  )

  for (j in seq_len(Ht)) {

    x <- Lambda_true[, j]
    sx <- sd(x)

    for (h in seq_len(Hf)) {

      y <- Lambda_draw[, h]
      sy <- sd(y)

      if (
        !is.finite(sx) ||
        !is.finite(sy) ||
        sx == 0 ||
        sy == 0
      ) {

        C[j, h] <- 0

      } else {

        C[j, h] <- abs(
          cor(x, y)
        )
      }
    }
  }

  C
}

match_true_factors <- function(
    Lambda_true,
    Lambda_draw) {

  C <- abs_cor_matrix(
    Lambda_true,
    Lambda_draw
  )

  assignment <- clue::solve_LSAP(
    C,
    maximum = TRUE
  )

  list(
    matched_cols =
      as.integer(assignment),
    abs_cor =
      C[
        cbind(
          seq_len(nrow(C)),
          as.integer(assignment)
        )
      ]
  )
}

## =============================================================================
## 9. MULTI-CHAIN HELPERS AND CONVERGENCE DIAGNOSTICS
## =============================================================================

bind_draw_arrays <- function(xs) {
  d <- dim(xs[[1]])
  if (is.null(d) || length(d) != 3L) {
    stop("bind_draw_arrays expects 3D arrays with draw as the first dimension.")
  }

  total <- sum(vapply(xs, function(x) dim(x)[1], integer(1)))
  out <- array(NA_real_, dim = c(total, d[2], d[3]))

  pos <- 1L
  for (x in xs) {
    n <- dim(x)[1]
    idx <- pos:(pos + n - 1L)
    out[idx, , ] <- x
    pos <- pos + n
  }
  out
}

combine_esp_fits <- function(fits) {
  if (length(fits) < 1L) stop("No chains supplied.")

  out <- list(
    Lambda = bind_draw_arrays(lapply(fits, `[[`, "Lambda")),
    gamma = do.call(rbind, lapply(fits, `[[`, "gamma")),
    phi = bind_draw_arrays(lapply(fits, `[[`, "phi")),
    theta = do.call(rbind, lapply(fits, `[[`, "theta")),
    tau = do.call(rbind, lapply(fits, `[[`, "tau")),
    kappa = unlist(lapply(fits, `[[`, "kappa"), use.names = FALSE),
    alpha = unlist(lapply(fits, `[[`, "alpha"), use.names = FALSE),
    xi2 = do.call(rbind, lapply(fits, `[[`, "xi2")),
    Hplus = unlist(lapply(fits, `[[`, "Hplus"), use.names = FALSE),
    prior = fits[[1]]$prior,
    hyper = fits[[1]]$hyper,
    Y_mean = fits[[1]]$Y_mean,
    settings = fits[[1]]$settings
  )

  out$settings$n_chains <- length(fits)
  out
}

extract_weak_chain_diagnostics <- function(
    fit,
    Lambda0,
    H_true_effective,
    H_fit) {

  Sdraw <- dim(fit$Lambda)[1]

  out <- data.frame(
    alpha = fit$alpha,
    kappa = fit$kappa,
    Hplus = fit$Hplus
  )

  # For the null c5=0 configuration, there is no true fifth factor.
  if (as.integer(H_true_effective) != 5L) {
    return(out)
  }

  gamma5 <- numeric(Sdraw)
  S5 <- numeric(Sdraw)

  for (s in seq_len(Sdraw)) {
    Lambda_s <- fit$Lambda[s, , , drop = TRUE]
    phi_s <- fit$phi[s, , , drop = TRUE]

    mt <- match_true_factors(
      Lambda_true = Lambda0[, 1:5, drop = FALSE],
      Lambda_draw = Lambda_s
    )

    h5 <- mt$matched_cols[5]
    gamma5[s] <- fit$gamma[s, h5]
    S5[s] <- sum(
      Lambda_s[, h5]^2 /
        (fit$kappa[s] * phi_s[, h5])
    )
  }

  out$gamma5 <- gamma5
  out$S5 <- S5
  out
}

safe_chain_diagnostic <- function(chain_vectors) {
  # All chains have the same retained length by construction.
  M <- do.call(cbind, chain_vectors)
  storage.mode(M) <- "double"

  if (any(!is.finite(M))) {
    return(c(rhat = NA_real_, ess_bulk = NA_real_, ess_tail = NA_real_))
  }

  # Constant across all chains is not a convergence problem (e.g. gamma5=1).
  if (diff(range(M)) == 0) {
    n_total <- length(M)
    return(c(rhat = 1, ess_bulk = n_total, ess_tail = n_total))
  }

  c(
    rhat = posterior::rhat(M),
    ess_bulk = posterior::ess_bulk(M),
    ess_tail = posterior::ess_tail(M)
  )
}

compute_convergence_diagnostics <- function(
    chain_diag,
    rhat_threshold = 1.01,
    ess_bulk_threshold = 400,
    ess_tail_threshold = 400) {

  vars <- Reduce(intersect, lapply(chain_diag, names))
  vars <- intersect(c("alpha", "kappa", "Hplus", "gamma5", "S5"), vars)

  rows <- lapply(vars, function(v) {
    z <- safe_chain_diagnostic(lapply(chain_diag, `[[`, v))
    data.frame(
      variable = v,
      rhat = unname(z["rhat"]),
      ess_bulk = unname(z["ess_bulk"]),
      ess_tail = unname(z["ess_tail"]),
      stringsAsFactors = FALSE
    )
  })

  d <- do.call(rbind, rows)
  d$pass <- with(
    d,
    is.finite(rhat) & rhat <= rhat_threshold &
      is.finite(ess_bulk) & ess_bulk >= ess_bulk_threshold &
      (
        variable %in% c("Hplus", "gamma5") |
          (is.finite(ess_tail) & ess_tail >= ess_tail_threshold)
      )
  )

  list(
    long = d,
    all_pass = all(d$pass),
    max_rhat = max(d$rhat, na.rm = TRUE),
    min_ess_bulk = min(d$ess_bulk, na.rm = TRUE),
    min_ess_tail = min(d$ess_tail, na.rm = TRUE)
  )
}

## =============================================================================
## 10. ACTIVATION THRESHOLD
## =============================================================================

activation_threshold <- function(
    alpha,
    H,
    p,
    prior) {

  target <- log(
    H / alpha
  )

  f <- function(S) {

    log_bf_esp(
      S = S,
      p = p,
      a0 = prior$a0,
      b0 = prior$b0,
      a1 = prior$a1,
      b1 = prior$b1
    ) - target
  }

  if (
    is.finite(f(0)) &&
    f(0) >= 0
  ) {
    return(0)
  }

  upper <- 1
  f_upper <- f(upper)

  while (
    is.finite(f_upper) &&
    f_upper < 0 &&
    upper < 1e12
  ) {

    upper <- upper * 2
    f_upper <- f(upper)
  }

  if (
    !is.finite(f_upper) ||
    f_upper < 0
  ) {
    return(NA_real_)
  }

  uniroot(
    f,
    interval = c(0, upper),
    tol = 1e-10
  )$root
}

## =============================================================================
## 11. SUMMARIZE ONE MCMC FIT
## =============================================================================

summarize_fit <- function(
    fit,
    Lambda0,
    H_true_effective,
    sweep,
    setting,
    setting_value,
    rep_id,
    c5 = NA_real_,
    rho5 = NA_real_,
    p_now,
    H_fit) {

  Sdraw <- dim(
    fit$Lambda
  )[1]

  Hplus_draw <- rowSums(
    fit$gamma
  )

  P_correct <- mean(
    Hplus_draw ==
      H_true_effective
  )

  T_draw <- vapply(
    seq_len(Sdraw),
    function(s) {

      activation_threshold(
        alpha = fit$alpha[s],
        H = H_fit,
        p = p_now,
        prior = fit$prior
      )
    },
    numeric(1)
  )

  # c5=0 signal configuration: fifth factor is absent.
  # Match only the four genuine factors and do not fabricate factor-5 measures.
  fifth_absent <-
    identical(
      as.integer(H_true_effective),
      4L
    )

  H_match <-
    if (fifth_absent) {
      4L
    } else {
      5L
    }

  gamma_true <- matrix(
    NA_real_,
    nrow = Sdraw,
    ncol = H_match
  )

  R_true <- matrix(
    NA_real_,
    nrow = Sdraw,
    ncol = H_match
  )

  redundant_active <- numeric(
    Sdraw
  )

  if (!fifth_absent) {

    gamma5 <- numeric(Sdraw)
    R5 <- numeric(Sdraw)
    S5 <- numeric(Sdraw)

  } else {

    gamma5 <- NULL
    R5 <- NULL
    S5 <- NULL
  }

  for (s in seq_len(Sdraw)) {

    Lambda_s <- fit$Lambda[
      s, , ,
      drop = TRUE
    ]

    phi_s <- fit$phi[
      s, , ,
      drop = TRUE
    ]

    mt <- match_true_factors(
      Lambda_true =
        Lambda0[
          ,
          seq_len(H_match),
          drop = FALSE
        ],
      Lambda_draw =
        Lambda_s
    )

    matched <- mt$matched_cols

    gamma_true[s, ] <-
      fit$gamma[
        s,
        matched
      ]

    R_true[s, ] <-
      mt$abs_cor

    unmatched <- setdiff(
      seq_len(H_fit),
      matched
    )

    redundant_active[s] <-
      if (length(unmatched) == 0L) {
        0
      } else {
        sum(
          fit$gamma[
            s,
            unmatched
          ]
        )
      }

    if (!fifth_absent) {

      h5 <- matched[5]

      gamma5[s] <-
        fit$gamma[
          s,
          h5
        ]

      R5[s] <-
        mt$abs_cor[5]

      S5[s] <- sum(
        Lambda_s[, h5]^2 /
          (
            fit$kappa[s] *
              phi_s[, h5]
          )
      )
    }
  }

  pi_strong <- colMeans(
    gamma_true[
      ,
      seq_len(min(4, H_match)),
      drop = FALSE
    ]
  )

  out <- tibble(
    sweep = sweep,
    setting = setting,
    setting_value =
      setting_value,
    rep = rep_id,
    c5 = c5,
    rho5 = rho5,
    p = p_now,
    H_fit = H_fit,
    H_true =
      H_true_effective,
    pi5 =
      if (fifth_absent) {
        NA_real_
      } else {
        mean(gamma5)
      },
    R5 =
      if (fifth_absent) {
        NA_real_
      } else {
        median(R5)
      },
    S5 =
      if (fifth_absent) {
        NA_real_
      } else {
        median(S5)
      },
    T =
      median(
        T_draw,
        na.rm = TRUE
      ),
    P_S5_above_T =
      if (fifth_absent) {
        NA_real_
      } else {
        mean(
          S5 > T_draw,
          na.rm = TRUE
        )
      },
    P_correct_H =
      P_correct,
    min_pi_1to4 =
      min(pi_strong),
    R4 =
      median(
        R_true[, 4]
      ),
    redundant_active_mean =
      mean(
        redundant_active
      ),
    P_no_redundant =
      mean(
        redundant_active == 0
      ),
    alpha_median =
      median(
        fit$alpha
      ),
    kappa_median =
      median(
        fit$kappa
      )
  )

  out
}

## =============================================================================
## 12. CHECKPOINTED MULTI-CHAIN FIT
## =============================================================================

run_one_fit <- function(
    Y,
    Lambda0,
    H_true_effective,
    sweep,
    setting,
    setting_value,
    rep_id,
    c5 = NA_real_,
    rho5 = NA_real_,
    H_fit,
    seed,
    checkpoint_name) {

  summary_path <- file.path(
    checkpoint_dir,
    paste0(checkpoint_name, "_multichain.rds")
  )

  if (file.exists(summary_path)) {
    cat("Reading checkpoint:", summary_path, "\n")
    return(readRDS(summary_path))
  }

  cat(
    "\nRunning ", sweep, " | ", setting, " | rep ", rep_id,
    " | p=", ncol(Y), " | H=", H_fit,
    " | chains=", n_chains, "\n", sep = ""
  )

  chain_ids <- seq_len(n_chains)

  run_chain <- function(chain_id) {
    chain_seed <- seed + 1000003L * (chain_id - 1L)

    esp_factor_mcmc(
      Y = Y,
      H = H_fit,
      hyper = hyper,
      n_iter = n_iter,
      burn = burn,
      thin = thin,
      seed = chain_seed,
      center = TRUE,
      progress = FALSE
    )
  }

  if (
    parallel_chains &&
      .Platform$OS.type != "windows" &&
      n_chains > 1L &&
      n_cores > 1L
  ) {
    fits <- parallel::mclapply(
      chain_ids,
      run_chain,
      mc.cores = min(n_cores, n_chains),
      mc.preschedule = TRUE,
      mc.set.seed = FALSE
    )
  } else {
    fits <- lapply(chain_ids, run_chain)
  }

  chain_diag <- lapply(
    fits,
    extract_weak_chain_diagnostics,
    Lambda0 = Lambda0,
    H_true_effective = H_true_effective,
    H_fit = H_fit
  )

  conv <- compute_convergence_diagnostics(
    chain_diag,
    rhat_threshold = rhat_threshold,
    ess_bulk_threshold = ess_bulk_threshold,
    ess_tail_threshold = ess_tail_threshold
  )

  if (!conv$all_pass) {
    warning(
      "Convergence flag for ", sweep, " / ", setting,
      " / rep ", rep_id,
      ": max Rhat = ", signif(conv$max_rhat, 4),
      ", min bulk ESS = ", round(conv$min_ess_bulk),
      ", min tail ESS = ", round(conv$min_ess_tail)
    )
  }

  # Pool retained draws only after convergence diagnostics have been computed
  # from the separate chains.
  fit <- combine_esp_fits(fits)
  rm(fits)
  gc(verbose = FALSE)

  out <- summarize_fit(
    fit = fit,
    Lambda0 = Lambda0,
    H_true_effective = H_true_effective,
    sweep = sweep,
    setting = setting,
    setting_value = setting_value,
    rep_id = rep_id,
    c5 = c5,
    rho5 = rho5,
    p_now = ncol(Y),
    H_fit = H_fit
  )

  out <- out %>%
    mutate(
      n_chains = n_chains,
      draws_per_chain = length(chain_diag[[1]]$alpha),
      convergence_pass = conv$all_pass,
      max_rhat = conv$max_rhat,
      min_ess_bulk = conv$min_ess_bulk,
      min_ess_tail = conv$min_ess_tail
    )

  # Add variable-specific Rhat/ESS columns.
  for (ii in seq_len(nrow(conv$long))) {
    vv <- conv$long$variable[ii]
    out[[paste0("rhat_", vv)]] <- conv$long$rhat[ii]
    out[[paste0("ess_bulk_", vv)]] <- conv$long$ess_bulk[ii]
    out[[paste0("ess_tail_", vv)]] <- conv$long$ess_tail[ii]
  }

  saveRDS(out, summary_path)
  out
}

## =============================================================================
## 13. RUN ALL SWEEPS
## =============================================================================

all_results <- list()
counter <- 0L

# Store baseline summaries by replication for reuse.
baseline_by_rep <- vector(
  "list",
  R
)

for (r in seq_len(R)) {

  cat("\n############################################################\n")
  cat("REPLICATION", r, "OF", R, "\n")
  cat("############################################################\n")

  components <-
    generate_replication_components(
      r
    )

  ## ---------------------------------------------------------------------------
  ## 12.1 SIGNAL STRENGTH
  ## ---------------------------------------------------------------------------

  for (j in seq_along(signal_grid)) {

    c5 <- signal_grid[j]
    L0 <- signal_loadings[[j]]

    Y <- generate_Y(
      components,
      L0
    )

    checkpoint_name <- sprintf(
      "signal_c5_%s_rep_%02d",
      gsub(
        "\\.",
        "p",
        format(c5, trim = TRUE)
      ),
      r
    )

    counter <- counter + 1L

    ans <- run_one_fit(
      Y = Y,
      Lambda0 = L0,
      H_true_effective =
        if (c5 == 0) 4L else 5L,
      sweep = "Signal strength",
      setting =
        paste0("c5 = ", c5),
      setting_value = c5,
      rep_id = r,
      c5 = c5,
      rho5 =
        support_fraction_baseline,
      H_fit = H_baseline,
      seed =
        mcmc_seed0 +
        100000L +
        1000L * r +
        j,
      checkpoint_name =
        checkpoint_name
    )

    all_results[[counter]] <-
      ans

    if (
      abs(
        c5 - c5_baseline
      ) < 1e-12
    ) {

      baseline_by_rep[[r]] <-
        ans
    }
  }

  if (
    is.null(
      baseline_by_rep[[r]]
    )
  ) {
    stop(
      "Baseline signal fit was not found for replication ",
      r
    )
  }

  ## ---------------------------------------------------------------------------
  ## 12.2 SPARSITY AT FIXED TRUE RAW ENERGY
  ## ---------------------------------------------------------------------------

  for (j in seq_along(rho5_grid)) {

    rho <- rho5_grid[j]

    if (
      abs(
        rho -
          support_fraction_baseline
      ) < 1e-12
    ) {

      ans <-
        baseline_by_rep[[r]] %>%
        mutate(
          sweep =
            "Sparsity",
          setting =
            paste0(
              "rho5 = ",
              rho
            ),
          setting_value =
            rho,
          rho5 =
            rho
        )

    } else {

      L0 <-
        sparsity_design$designs[[j]]$Lambda0

      Y <- generate_Y(
        components,
        L0
      )

      checkpoint_name <- sprintf(
        "sparsity_rho5_%s_rep_%02d",
        gsub(
          "\\.",
          "p",
          format(rho, trim = TRUE)
        ),
        r
      )

      ans <- run_one_fit(
        Y = Y,
        Lambda0 = L0,
        H_true_effective = 5L,
        sweep = "Sparsity",
        setting =
          paste0(
            "rho5 = ",
            rho
          ),
        setting_value = rho,
        rep_id = r,
        c5 = c5_baseline,
        rho5 = rho,
        H_fit = H_baseline,
        seed =
          mcmc_seed0 +
          200000L +
          1000L * r +
          j,
        checkpoint_name =
          checkpoint_name
      )
    }

    counter <- counter + 1L
    all_results[[counter]] <- ans
  }

  ## ---------------------------------------------------------------------------
  ## 12.3 NUMBER OF OBSERVED VARIABLES p
  ## ---------------------------------------------------------------------------

  for (j in seq_along(p_grid)) {

    p_now <- p_grid[j]

    if (
      p_now ==
        p_baseline
    ) {

      ans <-
        baseline_by_rep[[r]] %>%
        mutate(
          sweep =
            "Dimension",
          setting =
            paste0(
              "p = ",
              p_now
            ),
          setting_value =
            as.numeric(
              p_now
            ),
          p = p_now
        )

    } else {

      L0 <-
        dimension_loadings[[j]]

      Y <- generate_Y(
        components,
        L0
      )

      checkpoint_name <- sprintf(
        "dimension_p_%d_rep_%02d",
        p_now,
        r
      )

      ans <- run_one_fit(
        Y = Y,
        Lambda0 = L0,
        H_true_effective = 5L,
        sweep = "Dimension",
        setting =
          paste0(
            "p = ",
            p_now
          ),
        setting_value =
          as.numeric(
            p_now
          ),
        rep_id = r,
        c5 = c5_baseline,
        rho5 =
          support_fraction_baseline,
        H_fit = H_baseline,
        seed =
          mcmc_seed0 +
          300000L +
          1000L * r +
          j,
        checkpoint_name =
          checkpoint_name
      )
    }

    counter <- counter + 1L
    all_results[[counter]] <- ans
  }

  ## ---------------------------------------------------------------------------
  ## 12.4 TRUNCATION LEVEL H
  ## ---------------------------------------------------------------------------

  for (j in seq_along(H_grid)) {

    H_now <- H_grid[j]

    if (
      H_now ==
        H_baseline
    ) {

      ans <-
        baseline_by_rep[[r]] %>%
        mutate(
          sweep =
            "Truncation",
          setting =
            paste0(
              "H = ",
              H_now
            ),
          setting_value =
            as.numeric(
              H_now
            ),
          H_fit =
            H_now
        )

    } else {

      L0 <- Lambda0_baseline

      Y <- generate_Y(
        components,
        L0
      )

      checkpoint_name <- sprintf(
        "truncation_H_%d_rep_%02d",
        H_now,
        r
      )

      ans <- run_one_fit(
        Y = Y,
        Lambda0 = L0,
        H_true_effective = 5L,
        sweep = "Truncation",
        setting =
          paste0(
            "H = ",
            H_now
          ),
        setting_value =
          as.numeric(
            H_now
          ),
        rep_id = r,
        c5 = c5_baseline,
        rho5 =
          support_fraction_baseline,
        H_fit = H_now,
        seed =
          mcmc_seed0 +
          400000L +
          1000L * r +
          j,
        checkpoint_name =
          checkpoint_name
      )
    }

    counter <- counter + 1L
    all_results[[counter]] <- ans
  }

  # Save progress after every completed replication.
  current_results <- bind_rows(
    all_results
  )

  write.csv(
    current_results,
    file.path(
      results_dir,
      "replication_results_partial.csv"
    ),
    row.names = FALSE
  )
}

replication_results <- bind_rows(
  all_results
)

write.csv(
  replication_results,
  file.path(
    results_dir,
    "replication_results.csv"
  ),
  row.names = FALSE
)


# Convergence summary for all fitted dataset/configuration combinations.
conv_cols <- grep(
  "^(sweep|setting|setting_value|rep|p|H_fit|n_chains|draws_per_chain|convergence_pass|max_rhat|min_ess_bulk|min_ess_tail|rhat_|ess_bulk_|ess_tail_)",
  names(replication_results),
  value = TRUE
)

write.csv(
  replication_results[, conv_cols, drop = FALSE],
  file.path(results_dir, "convergence_diagnostics.csv"),
  row.names = FALSE
)

cat(
  "\nConvergence pass rate =",
  mean(replication_results$convergence_pass),
  "(", sum(replication_results$convergence_pass),
  "of", nrow(replication_results), "rows )\n"
)

## =============================================================================
## 14. SAVE DESIGN MANIFEST
## =============================================================================

design_manifest <- tibble(
  quantity = c(
    "N",
    "p_baseline",
    "H_true",
    "H_baseline",
    "support_fraction_baseline",
    "overlap_fraction",
    "c5_baseline",
    "R",
    "n_chains",
    "n_iter",
    "burn",
    "thin",
    "rhat_threshold",
    "ess_bulk_threshold",
    "ess_tail_threshold",
    "a_phi",
    "c_phi",
    "d_phi"
  ),
  value = c(
    N,
    p_baseline,
    H_true,
    H_baseline,
    support_fraction_baseline,
    overlap_fraction,
    c5_baseline,
    R,
    n_chains,
    n_iter,
    burn,
    thin,
    rhat_threshold,
    ess_bulk_threshold,
    ess_tail_threshold,
    hyper$a_phi,
    hyper$c_phi,
    hyper$d_phi
  )
)

write.csv(
  design_manifest,
  file.path(
    results_dir,
    "design_manifest.csv"
  ),
  row.names = FALSE
)

cat("\n============================================================\n")
cat("SIMULATIONS COMPLETE\n")
cat("============================================================\n")
cat(
  "Replication-level results:\n",
  file.path(
    results_dir,
    "replication_results.csv"
  ),
  "\n\n"
)
cat(
  "Convergence diagnostics:\n",
  file.path(results_dir, "convergence_diagnostics.csv"),
  "\n\n"
)
cat(
  "Now run:\n",
  'source("report_simulations.R")',
  "\n"
)

###############################################################################
# END
###############################################################################
