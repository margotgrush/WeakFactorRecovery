
###############################################################################
# REPORT FINAL ESP SIMULATION RESULTS
#
# Reads:
#   replication_results.csv in the selected simulation output directory
#
# Produces:
#   - simulation_summary.csv
#   - simulation_table_full.tex
#   - simulation_table_compact.tex
#   - figure_main_activation.pdf/png
#   - figure_energy_threshold.pdf/png
#   - figure_loading_recovery.pdf/png
#   - guardrail_summary.csv
#
# Run AFTER:
#   source("run_simulations.R")
#
# Then:
#   source("report_simulations.R")
###############################################################################

rm(list = ls())

## ---- packages ----------------------------------------------------------------
required_pkgs <- c(
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2",
  "patchwork",
  "knitr"
)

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
library(tidyr)
library(tibble)
library(ggplot2)
library(patchwork)

mcmc_version <- Sys.getenv("ESP_MCMC_VERSION", "10k")
if (!mcmc_version %in% c("10k", "30k")) stop("ESP_MCMC_VERSION must be 10k or 30k.")
out_dir <- file.path("output", mcmc_version)
results_dir <- file.path(out_dir, "results")
plots_dir <- file.path(out_dir, "plots")
tables_dir <- file.path(out_dir, "tables")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tables_dir, showWarnings = FALSE, recursive = TRUE)

results_file <- file.path(
  results_dir,
  "replication_results.csv"
)

if (
  !file.exists(
    results_file
  )
) {
  stop(
    "Cannot find ",
    results_file,
    ". Run the simulation script first."
  )
}

dat <- read.csv(
  results_file,
  stringsAsFactors = FALSE
)

## =============================================================================
## 1. ORDERING AND LABELS
## =============================================================================

sweep_levels <- c(
  "Signal strength",
  "Sparsity",
  "Dimension",
  "Truncation"
)

dat$sweep <- factor(
  dat$sweep,
  levels = sweep_levels
)

dat <- dat %>%
  arrange(
    sweep,
    setting_value,
    rep
  )

## =============================================================================
## 2. SUMMARY STATISTICS ACROSS R=20 DATASETS
## =============================================================================

median_iqr_numeric <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (
    length(x) == 0L
  ) {
    return(
      c(
        median = NA_real_,
        q25 = NA_real_,
        q75 = NA_real_
      )
    )
  }

  q <- quantile(
    x,
    probs = c(
      0.25,
      0.50,
      0.75
    ),
    names = FALSE
  )

  c(
    median = q[2],
    q25 = q[1],
    q75 = q[3]
  )
}

summary_list <- lapply(
  split(
    dat,
    interaction(
      dat$sweep,
      dat$setting,
      drop = TRUE,
      lex.order = TRUE
    )
  ),
  function(d) {

    pi5_s <- median_iqr_numeric(
      d$pi5
    )

    R5_s <- median_iqr_numeric(
      d$R5
    )

    S5_s <- median_iqr_numeric(
      d$S5
    )

    T_s <- median_iqr_numeric(
      d$T
    )

    PH_s <- median_iqr_numeric(
      d$P_correct_H
    )

    tibble(
      sweep =
        as.character(
          d$sweep[1]
        ),
      setting =
        d$setting[1],
      setting_value =
        d$setting_value[1],
      pi5_med = pi5_s["median"],
      pi5_q25 = pi5_s["q25"],
      pi5_q75 = pi5_s["q75"],
      R5_med = R5_s["median"],
      R5_q25 = R5_s["q25"],
      R5_q75 = R5_s["q75"],
      S5_med = S5_s["median"],
      S5_q25 = S5_s["q25"],
      S5_q75 = S5_s["q75"],
      T_med = T_s["median"],
      T_q25 = T_s["q25"],
      T_q75 = T_s["q75"],
      P_correct_med = PH_s["median"],
      P_correct_q25 = PH_s["q25"],
      P_correct_q75 = PH_s["q75"],
      min_pi_1to4_med =
        median(
          d$min_pi_1to4,
          na.rm = TRUE
        ),
      redundant_active_med =
        median(
          d$redundant_active_mean,
          na.rm = TRUE
        ),
      P_no_redundant_med =
        median(
          d$P_no_redundant,
          na.rm = TRUE
        )
    )
  }
)

summary_df <- bind_rows(
  summary_list
) %>%
  mutate(
    sweep = factor(
      sweep,
      levels = sweep_levels
    )
  ) %>%
  arrange(
    sweep,
    setting_value
  )

write.csv(
  summary_df,
  file.path(
    results_dir,
    "simulation_summary.csv"
  ),
  row.names = FALSE
)

## =============================================================================
## 3. PAPER TABLES
## =============================================================================

fmt <- function(
    med,
    q25,
    q75,
    digits = 3L) {

  if (
    !is.finite(med)
  ) {
    return("--")
  }

  paste0(
    formatC(
      med,
      digits = digits,
      format = "f"
    ),
    " [",
    formatC(
      q25,
      digits = digits,
      format = "f"
    ),
    ", ",
    formatC(
      q75,
      digits = digits,
      format = "f"
    ),
    "]"
  )
}

table_full <- summary_df %>%
  mutate(
    pi5 = mapply(
      fmt,
      pi5_med,
      pi5_q25,
      pi5_q75
    ),
    R5 = mapply(
      fmt,
      R5_med,
      R5_q25,
      R5_q75
    ),
    S5 = mapply(
      fmt,
      S5_med,
      S5_q25,
      S5_q75
    ),
    T = mapply(
      fmt,
      T_med,
      T_q25,
      T_q75
    ),
    P_correct = mapply(
      fmt,
      P_correct_med,
      P_correct_q25,
      P_correct_q75
    )
  ) %>%
  transmute(
    Sweep =
      as.character(sweep),
    Setting =
      setting,
    `pi5` =
      pi5,
    `R5` =
      R5,
    `S5` =
      S5,
    `T` =
      T,
    `P(correct H+)` =
      P_correct
  )

write.csv(
  table_full,
  file.path(
    tables_dir,
    "simulation_table_full.csv"
  ),
  row.names = FALSE
)

latex_full <- knitr::kable(
  table_full,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  align = c(
    "l",
    "l",
    "c",
    "c",
    "c",
    "c",
    "c"
  ),
  caption = paste(
    "Weak-factor recovery under the ESP prior.",
    "Entries are medians [interquartile ranges] across",
    "$R=20$ independently simulated datasets."
  ),
  label =
    "tab:simulation_results_full"
)

writeLines(
  latex_full,
  file.path(
    tables_dir,
    "simulation_table_full.tex"
  )
)

# Compact main-paper table: activation, structural recovery, correct dimension.
table_compact <- table_full %>%
  select(
    Sweep,
    Setting,
    `pi5`,
    `R5`,
    `P(correct H+)`
  )

latex_compact <- knitr::kable(
  table_compact,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  align = c(
    "l",
    "l",
    "c",
    "c",
    "c"
  ),
  caption = paste(
    "Weak-factor activation and recovery.",
    "Entries are medians [interquartile ranges] across",
    "$R=20$ datasets."
  ),
  label =
    "tab:simulation_results"
)

writeLines(
  latex_compact,
  file.path(
    tables_dir,
    "simulation_table_compact.tex"
  )
)

## =============================================================================
## 4. GUARDRAIL SUMMARY
## =============================================================================

guardrail_summary <- summary_df %>%
  select(
    sweep,
    setting,
    min_pi_1to4_med,
    redundant_active_med,
    P_no_redundant_med
  )

write.csv(
  guardrail_summary,
  file.path(
    results_dir,
    "guardrail_summary.csv"
  ),
  row.names = FALSE
)

## =============================================================================
## 5. COMMON PLOT HELPERS
## =============================================================================

make_activation_panel <- function(
    raw,
    summ,
    sweep_name,
    xlab_expr,
    title,
    breaks = NULL,
    filter_positive_signal = FALSE) {

  d <- raw %>%
    filter(
      as.character(sweep) ==
        sweep_name
    )

  s <- summ %>%
    filter(
      as.character(sweep) ==
        sweep_name
    )

  if (
    filter_positive_signal
  ) {

    d <- d %>%
      filter(
        is.finite(pi5)
      )

    s <- s %>%
      filter(
        is.finite(pi5_med)
      )
  }

  g <- ggplot(
    d,
    aes(
      x = setting_value,
      y = pi5
    )
  ) +
    geom_jitter(
      width =
        if (sweep_name == "Dimension") 3 else 0.006,
      height = 0,
      alpha = 0.35,
      size = 1.4
    ) +
    geom_linerange(
      data = s,
      aes(
        x = setting_value,
        ymin = pi5_q25,
        ymax = pi5_q75
      ),
      inherit.aes = FALSE,
      linewidth = 0.65
    ) +
    geom_line(
      data = s,
      aes(
        x = setting_value,
        y = pi5_med
      ),
      inherit.aes = FALSE,
      linewidth = 0.7
    ) +
    geom_point(
      data = s,
      aes(
        x = setting_value,
        y = pi5_med
      ),
      inherit.aes = FALSE,
      size = 2.2
    ) +
    scale_y_continuous(
      limits = c(0, 1)
    ) +
    labs(
      x = xlab_expr,
      y = expression(pi[5]),
      title = title
    ) +
    theme_bw(
      base_size = 10
    )

  if (
    !is.null(
      breaks
    )
  ) {

    g <- g +
      scale_x_continuous(
        breaks = breaks
      )
  }

  g
}

## =============================================================================
## 6. MAIN FIGURE: ACTIVATION ACROSS FOUR SWEEPS
## =============================================================================

p_signal <- make_activation_panel(
  raw = dat,
  summ = summary_df,
  sweep_name =
    "Signal strength",
  xlab_expr =
    expression(c[5]),
  title =
    "(a) Signal strength",
  breaks =
    c(
      0.20,
      0.25,
      0.30,
      0.35,
      0.40,
      0.50
    ),
  filter_positive_signal = TRUE
)

p_sparse <- make_activation_panel(
  raw = dat,
  summ = summary_df,
  sweep_name =
    "Sparsity",
  xlab_expr =
    expression(rho[5]),
  title =
    "(b) Sparsity at fixed raw energy",
  breaks =
    c(
      0.05,
      0.10,
      0.20,
      0.30,
      0.40
    )
)

p_dimension <- make_activation_panel(
  raw = dat,
  summ = summary_df,
  sweep_name =
    "Dimension",
  xlab_expr =
    expression(p),
  title =
    "(c) Number of observed variables",
  breaks =
    c(
      50,
      100,
      200,
      400
    )
)

p_H <- make_activation_panel(
  raw = dat,
  summ = summary_df,
  sweep_name =
    "Truncation",
  xlab_expr =
    expression(H),
  title =
    "(d) Truncation level",
  breaks =
    c(
      6,
      8,
      10,
      15,
      20,
      30
    )
)

figure_activation <-
  (
    p_signal +
      p_sparse
  ) /
  (
    p_dimension +
      p_H
  )

ggsave(
  file.path(
    plots_dir,
    "figure_main_activation.pdf"
  ),
  figure_activation,
  width = 10,
  height = 7
)

ggsave(
  file.path(
    plots_dir,
    "figure_main_activation.png"
  ),
  figure_activation,
  width = 10,
  height = 7,
  dpi = 300
)

## =============================================================================
## 7. STANDARDIZED ENERGY RELATIVE TO THRESHOLD
## =============================================================================

make_energy_panel <- function(
    summ,
    sweep_name,
    xlab_expr,
    title,
    breaks = NULL) {

  d <- summ %>%
    filter(
      as.character(sweep) ==
        sweep_name,
      is.finite(S5_med),
      is.finite(T_med)
    ) %>%
    select(
      setting_value,
      S5_med,
      T_med
    ) %>%
    pivot_longer(
      cols = c(
        S5_med,
        T_med
      ),
      names_to = "quantity",
      values_to = "value"
    ) %>%
    mutate(
      quantity = recode(
        quantity,
        S5_med = "S5",
        T_med = "T"
      )
    )

  g <- ggplot(
    d,
    aes(
      x = setting_value,
      y = value,
      linetype = quantity,
      shape = quantity
    )
  ) +
    geom_line() +
    geom_point(
      size = 2
    ) +
    labs(
      x = xlab_expr,
      y =
        "Median standardized energy / threshold",
      title = title,
      linetype = NULL,
      shape = NULL
    ) +
    theme_bw(
      base_size = 10
    )

  if (
    !is.null(
      breaks
    )
  ) {

    g <- g +
      scale_x_continuous(
        breaks = breaks
      )
  }

  g
}

e_signal <- make_energy_panel(
  summary_df,
  "Signal strength",
  expression(c[5]),
  "(a) Signal strength",
  c(
    0.20,
    0.25,
    0.30,
    0.35,
    0.40,
    0.50
  )
)

e_sparse <- make_energy_panel(
  summary_df,
  "Sparsity",
  expression(rho[5]),
  "(b) Sparsity",
  c(
    0.05,
    0.10,
    0.20,
    0.30,
    0.40
  )
)

e_dimension <- make_energy_panel(
  summary_df,
  "Dimension",
  expression(p),
  "(c) Dimension",
  c(
    50,
    100,
    200,
    400
  )
)

e_H <- make_energy_panel(
  summary_df,
  "Truncation",
  expression(H),
  "(d) Truncation",
  c(
    6,
    8,
    10,
    15,
    20,
    30
  )
)

figure_energy <-
  (
    e_signal +
      e_sparse
  ) /
  (
    e_dimension +
      e_H
  )

ggsave(
  file.path(
    plots_dir,
    "figure_energy_threshold.pdf"
  ),
  figure_energy,
  width = 10,
  height = 7
)

ggsave(
  file.path(
    plots_dir,
    "figure_energy_threshold.png"
  ),
  figure_energy,
  width = 10,
  height = 7,
  dpi = 300
)

## =============================================================================
## 8. LOADING RECOVERY R5
## =============================================================================

make_R_panel <- function(
    raw,
    summ,
    sweep_name,
    xlab_expr,
    title,
    breaks = NULL) {

  d <- raw %>%
    filter(
      as.character(sweep) ==
        sweep_name,
      is.finite(R5)
    )

  s <- summ %>%
    filter(
      as.character(sweep) ==
        sweep_name,
      is.finite(R5_med)
    )

  g <- ggplot(
    d,
    aes(
      x = setting_value,
      y = R5
    )
  ) +
    geom_jitter(
      width =
        if (sweep_name == "Dimension") 3 else 0.006,
      height = 0,
      alpha = 0.35,
      size = 1.4
    ) +
    geom_linerange(
      data = s,
      aes(
        x = setting_value,
        ymin = R5_q25,
        ymax = R5_q75
      ),
      inherit.aes = FALSE,
      linewidth = 0.65
    ) +
    geom_line(
      data = s,
      aes(
        x = setting_value,
        y = R5_med
      ),
      inherit.aes = FALSE,
      linewidth = 0.7
    ) +
    geom_point(
      data = s,
      aes(
        x = setting_value,
        y = R5_med
      ),
      inherit.aes = FALSE,
      size = 2.2
    ) +
    scale_y_continuous(
      limits = c(0, 1)
    ) +
    labs(
      x = xlab_expr,
      y = expression(R[5]),
      title = title
    ) +
    theme_bw(
      base_size = 10
    )

  if (
    !is.null(
      breaks
    )
  ) {

    g <- g +
      scale_x_continuous(
        breaks = breaks
      )
  }

  g
}

r_signal <- make_R_panel(
  dat,
  summary_df,
  "Signal strength",
  expression(c[5]),
  "(a) Signal strength",
  c(
    0.20,
    0.25,
    0.30,
    0.35,
    0.40,
    0.50
  )
)

r_sparse <- make_R_panel(
  dat,
  summary_df,
  "Sparsity",
  expression(rho[5]),
  "(b) Sparsity",
  c(
    0.05,
    0.10,
    0.20,
    0.30,
    0.40
  )
)

r_dimension <- make_R_panel(
  dat,
  summary_df,
  "Dimension",
  expression(p),
  "(c) Dimension",
  c(
    50,
    100,
    200,
    400
  )
)

r_H <- make_R_panel(
  dat,
  summary_df,
  "Truncation",
  expression(H),
  "(d) Truncation",
  c(
    6,
    8,
    10,
    15,
    20,
    30
  )
)

figure_R <-
  (
    r_signal +
      r_sparse
  ) /
  (
    r_dimension +
      r_H
  )

ggsave(
  file.path(
    plots_dir,
    "figure_loading_recovery.pdf"
  ),
  figure_R,
  width = 10,
  height = 7
)

ggsave(
  file.path(
    plots_dir,
    "figure_loading_recovery.png"
  ),
  figure_R,
  width = 10,
  height = 7,
  dpi = 300
)

## =============================================================================
## 9. PRINT RESULTS
## =============================================================================

cat("\n============================================================\n")
cat("SIMULATION SUMMARY\n")
cat("============================================================\n")
print(
  summary_df,
  n = Inf
)

cat("\n============================================================\n")
cat("COMPACT PAPER TABLE\n")
cat("============================================================\n")
print(
  table_compact,
  n = Inf
)

cat("\nFiles written to:", out_dir, "\n")
cat(
  "- simulation_summary.csv\n",
  "- simulation_table_full.csv\n",
  "- simulation_table_full.tex\n",
  "- simulation_table_compact.tex\n",
  "- figure_main_activation.pdf/png\n",
  "- figure_energy_threshold.pdf/png\n",
  "- figure_loading_recovery.pdf/png\n",
  "- guardrail_summary.csv\n"
)

###############################################################################
# END
###############################################################################
