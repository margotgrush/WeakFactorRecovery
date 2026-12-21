
###############################################################################
# ESP Gaussian factor model MCMC
#
# Model:
#   y_n = Lambda f_n + eps_n
#   f_n ~ N_H(0, I_H)
#   eps_n ~ N_p(0, diag(xi2))
#
#   lambda_ih | kappa, theta_h, phi_ih
#       ~ N(0, kappa * theta_h * phi_ih)
#
#   kappa ~ IG(a_kappa, b_kappa)
#
#   phi_ih | beta_i ~ IG(a_phi, beta_i)
#   beta_i ~ Gamma(c_phi, d_phi)       [shape-rate]
#
#   theta_h | gamma_h = g ~ IG(a_g, b_g),  g in {0,1}
#   gamma_h | tau_h ~ Bernoulli(tau_h)
#   tau_h | alpha, H ~ Beta(alpha/H, 1)
#   alpha ~ Gamma(a_alpha, b_alpha)    [shape-rate]
#
#   xi_i^2 ~ IG(a_xi, b_xi)
#
# Inverse-gamma convention:
#   p(x) = b^a / Gamma(a) * x^(-(a+1)) * exp(-b/x)
#
# The gamma_h update is partially collapsed:
# theta_h and tau_h are integrated out when sampling gamma_h, yielding
#
#   posterior slab-to-spike odds
#      = (alpha/H) * BF_h(S_h, p),
#
# exactly as derived in the paper. theta_h and tau_h are then redrawn from
# their full conditionals.
###############################################################################

## ---- helpers -----------------------------------------------------------------

rinvgamma_ss <- function(n, shape, scale) {
  # IG(shape, scale) under p(x) propto x^(-shape-1) exp(-scale/x)
  1 / rgamma(n, shape = shape, rate = scale)
}

log_bf_esp <- function(S, p, a0, b0, a1, b1) {
  # Slab-to-spike Bayes factor: m_1(lambda_h) / m_0(lambda_h)
  #
  # S can be scalar or vector.
  a1 * log(b1) - a0 * log(b0) +
    lgamma(a1 + p / 2) - lgamma(a0 + p / 2) +
    lgamma(a0) - lgamma(a1) +
    (a0 + p / 2) * log(b0 + S / 2) -
    (a1 + p / 2) * log(b1 + S / 2)
}

default_esp_hyper <- function() {
  # These defaults are explicit working values for the simulation code.
  # Keep them synchronized with the values reported in the manuscript.
  #
  # The spike has substantially larger shape and much smaller mean
  # than the slab:
  #   E(theta | spike) = b0/(a0-1) = 0.05
  #   E(theta | slab)  = b1/(a1-1) = 0.50
  #
  # Local-scale defaults below use the requested (a_phi,c_phi,d_phi) = (1.5,1.5,1).
  # All other hyperparameters are unchanged from the final simulation code.
  list(
    # residual variances xi_i^2
    a_xi = 3,
    b_xi = 2,

    # global loading shrinkage kappa
    a_kappa = 3,
    b_kappa = 1,

    # local loading shrinkage phi_ih | beta_i
    a_phi = 1.5,
    c_phi = 1.5,
    d_phi = 1,

    # ESP spike/slab on theta_h
    a0 = 20,
    b0 = 0.95,   # spike mean = 0.95 / 19 = 0.05
    a1 = 3,
    b1 = 1.00,   # slab mean  = 1 / 2 = 0.50

    # alpha ~ Gamma(a_alpha, b_alpha), shape-rate
    a_alpha = 8,
    b_alpha = 2
  )
}

check_esp_hyper <- function(hyper) {
  needed <- c(
    "a_xi", "b_xi",
    "a_kappa", "b_kappa",
    "a_phi", "c_phi", "d_phi",
    "a0", "b0", "a1", "b1",
    "a_alpha", "b_alpha"
  )

  missing <- setdiff(needed, names(hyper))
  if (length(missing) > 0L) {
    stop("Missing hyperparameters: ", paste(missing, collapse = ", "))
  }

  vals <- unlist(hyper[needed], use.names = TRUE)
  if (any(!is.finite(vals)) || any(vals <= 0)) {
    stop("All ESP hyperparameters must be finite and strictly positive.")
  }

  if (hyper$a0 <= hyper$a1) {
    warning(
      "The current paper assumes a spike shape a0 larger than slab shape a1; ",
      "here a0 <= a1."
    )
  }

  invisible(TRUE)
}

## ---- initialization -----------------------------------------------------------

initialize_esp_state <- function(Y, H, hyper, seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  N <- nrow(Y)
  p <- ncol(Y)

  # PCA-based starting scores. H is <= min(N,p) in the planned simulations.
  sv <- svd(Y, nu = H, nv = H)

  F <- sv$u[, seq_len(H), drop = FALSE] * sqrt(N)

  # Since F'F is approximately N I under this scaling:
  # p x H loading initialization because crossprod(Y,F) is p x H.
  Lambda <- crossprod(Y, F) / N

  # Working residual covariance.
  resid <- Y - F %*% t(Lambda)
  xi2 <- pmax(colMeans(resid^2), 1e-4)

  kappa <- hyper$b_kappa / (hyper$a_kappa + 1)
  phi <- matrix(1, nrow = p, ncol = H)
  beta_phi <- rep(hyper$c_phi / hyper$d_phi, p)

  alpha <- hyper$a_alpha / hyper$b_alpha

  # Initial collapsed gamma probabilities with kappa=O(1), phi=1.
  S_h <- colSums(Lambda^2 / (kappa * phi))
  log_odds <- log(alpha) - log(H) +
    log_bf_esp(
      S_h, p,
      hyper$a0, hyper$b0,
      hyper$a1, hyper$b1
    )
  prob_active <- plogis(log_odds)
  gamma <- rbinom(H, size = 1, prob = prob_active)

  # Avoid a completely empty initialization.
  if (sum(gamma) == 0L) {
    gamma[which.max(prob_active)] <- 1L
  }

  a_g <- ifelse(gamma == 1L, hyper$a1, hyper$a0)
  b_g <- ifelse(gamma == 1L, hyper$b1, hyper$b0)

  theta <- rinvgamma_ss(
    H,
    shape = a_g + p / 2,
    scale = b_g + S_h / 2
  )

  tau <- rbeta(
    H,
    shape1 = alpha / H + gamma,
    shape2 = 1 + (1 - gamma)
  )

  list(
    F = F,
    Lambda = Lambda,
    xi2 = xi2,
    kappa = kappa,
    phi = phi,
    beta_phi = beta_phi,
    theta = theta,
    gamma = gamma,
    tau = tau,
    alpha = alpha
  )
}

## ---- Gibbs sampler ------------------------------------------------------------

esp_factor_mcmc <- function(
    Y,
    H,
    hyper = default_esp_hyper(),
    n_iter = 10000L,
    burn = 5000L,
    thin = 5L,
    seed = 1L,
    center = TRUE,
    progress = TRUE,
    progress_every = 250L) {

  check_esp_hyper(hyper)

  Y <- as.matrix(Y)
  storage.mode(Y) <- "double"

  N <- nrow(Y)
  p <- ncol(Y)

  if (H < 1L || H > min(N, p)) {
    stop("H must satisfy 1 <= H <= min(N,p).")
  }
  if (burn >= n_iter) stop("burn must be smaller than n_iter.")
  if (thin < 1L) stop("thin must be >= 1.")

  if (center) {
    Y_mean <- colMeans(Y)
    Y <- sweep(Y, 2, Y_mean, "-")
  } else {
    Y_mean <- rep(0, p)
  }

  set.seed(seed)

  state <- initialize_esp_state(
    Y = Y,
    H = H,
    hyper = hyper,
    seed = seed + 17L
  )

  F <- state$F
  Lambda <- state$Lambda
  xi2 <- state$xi2
  kappa <- state$kappa
  phi <- state$phi
  beta_phi <- state$beta_phi
  theta <- state$theta
  gamma <- state$gamma
  tau <- state$tau
  alpha <- state$alpha

  keep_iter <- which(
    seq_len(n_iter) > burn &
      ((seq_len(n_iter) - burn) %% thin == 0L)
  )
  S_keep <- length(keep_iter)

  if (S_keep < 1L) {
    stop("No posterior draws retained. Check n_iter, burn, and thin.")
  }

  Lambda_save <- array(NA_real_, dim = c(S_keep, p, H))
  gamma_save <- matrix(NA_integer_, nrow = S_keep, ncol = H)
  phi_save <- array(NA_real_, dim = c(S_keep, p, H))
  theta_save <- matrix(NA_real_, nrow = S_keep, ncol = H)
  tau_save <- matrix(NA_real_, nrow = S_keep, ncol = H)

  kappa_save <- numeric(S_keep)
  alpha_save <- numeric(S_keep)
  xi2_save <- matrix(NA_real_, nrow = S_keep, ncol = p)
  Hplus_save <- integer(S_keep)

  keep_pos <- 0L

  # Residual is maintained through factor-score and loading updates.
  Rmat <- Y - F %*% t(Lambda)

  for (iter in seq_len(n_iter)) {

    ## ------------------------------------------------------------------------
    ## 1. Update factor scores F, one factor column at a time.
    ## ------------------------------------------------------------------------
    for (h in seq_len(H)) {

      # Remove old h-th contribution from the residual.
      Rmat <- Rmat + tcrossprod(F[, h], Lambda[, h])

      weighted_lambda <- Lambda[, h] / xi2
      post_var_f <- 1 / (
        1 + sum(Lambda[, h] * weighted_lambda)
      )

      post_mean_f <- as.numeric(
        post_var_f * (Rmat %*% weighted_lambda)
      )

      F[, h] <- post_mean_f +
        sqrt(post_var_f) * rnorm(N)

      # Put new h-th contribution back.
      Rmat <- Rmat - tcrossprod(F[, h], Lambda[, h])
    }

    ## ------------------------------------------------------------------------
    ## 2. Update loading columns Lambda[,h].
    ##    Conditional on F, all p entries in a column can be updated together.
    ## ------------------------------------------------------------------------
    for (h in seq_len(H)) {

      Rmat <- Rmat + tcrossprod(F[, h], Lambda[, h])

      ss_f <- sum(F[, h]^2)

      prior_var <- kappa * theta[h] * phi[, h]
      prior_var <- pmax(prior_var, 1e-14)

      post_var_lambda <- 1 / (
        ss_f / xi2 + 1 / prior_var
      )

      score <- as.numeric(crossprod(F[, h], Rmat))

      post_mean_lambda <- post_var_lambda * (score / xi2)

      Lambda[, h] <- post_mean_lambda +
        sqrt(post_var_lambda) * rnorm(p)

      Rmat <- Rmat - tcrossprod(F[, h], Lambda[, h])
    }

    # Recompute exactly to avoid accumulated floating-point drift.
    Rmat <- Y - F %*% t(Lambda)

    ## ------------------------------------------------------------------------
    ## 3. Update idiosyncratic variances xi_i^2.
    ## ------------------------------------------------------------------------
    rss <- colSums(Rmat^2)

    xi2 <- rinvgamma_ss(
      p,
      shape = hyper$a_xi + N / 2,
      scale = hyper$b_xi + rss / 2
    )
    xi2 <- pmax(xi2, 1e-12)

    ## ------------------------------------------------------------------------
    ## 4. Update global shrinkage kappa.
    ## ------------------------------------------------------------------------
    theta_mat <- matrix(
      theta,
      nrow = p,
      ncol = H,
      byrow = TRUE
    )

    scale_kappa <- hyper$b_kappa +
      0.5 * sum(
        Lambda^2 / pmax(theta_mat * phi, 1e-14)
      )

    kappa <- rinvgamma_ss(
      1,
      shape = hyper$a_kappa + p * H / 2,
      scale = scale_kappa
    )
    kappa <- max(kappa, 1e-14)

    ## ------------------------------------------------------------------------
    ## 5. Update local scales phi_ih.
    ## ------------------------------------------------------------------------
    theta_mat <- matrix(
      theta,
      nrow = p,
      ncol = H,
      byrow = TRUE
    )

    beta_mat <- matrix(
      beta_phi,
      nrow = p,
      ncol = H,
      byrow = FALSE
    )

    scale_phi <- beta_mat +
      Lambda^2 / pmax(2 * kappa * theta_mat, 1e-14)

    phi <- matrix(
      rinvgamma_ss(
        p * H,
        shape = hyper$a_phi + 0.5,
        scale = as.vector(scale_phi)
      ),
      nrow = p,
      ncol = H
    )
    phi <- pmax(phi, 1e-14)

    ## ------------------------------------------------------------------------
    ## 6. Update beta_phi_i.
    ## ------------------------------------------------------------------------
    beta_phi <- rgamma(
      p,
      shape = hyper$c_phi + H * hyper$a_phi,
      rate = hyper$d_phi + rowSums(1 / phi)
    )
    beta_phi <- pmax(beta_phi, 1e-14)

    ## ------------------------------------------------------------------------
    ## 7. Partially collapsed ESP update for gamma_h.
    ##
    ## S_h = sum_i lambda_ih^2 / (kappa phi_ih)
    ## posterior log-odds = log(alpha/H) + log BF_h(S_h,p)
    ## ------------------------------------------------------------------------
    S_h <- colSums(Lambda^2 / (kappa * phi))

    log_BF <- log_bf_esp(
      S = S_h,
      p = p,
      a0 = hyper$a0,
      b0 = hyper$b0,
      a1 = hyper$a1,
      b1 = hyper$b1
    )

    log_odds <- log(alpha) - log(H) + log_BF
    prob_active <- plogis(log_odds)

    gamma <- rbinom(H, size = 1, prob = prob_active)

    ## ------------------------------------------------------------------------
    ## 8. Update theta_h | gamma_h, Lambda, kappa, phi.
    ## ------------------------------------------------------------------------
    a_g <- ifelse(gamma == 1L, hyper$a1, hyper$a0)
    b_g <- ifelse(gamma == 1L, hyper$b1, hyper$b0)

    theta <- rinvgamma_ss(
      H,
      shape = a_g + p / 2,
      scale = b_g + S_h / 2
    )
    theta <- pmax(theta, 1e-14)

    ## ------------------------------------------------------------------------
    ## 9. Update tau_h | gamma_h, alpha.
    ## ------------------------------------------------------------------------
    tau <- rbeta(
      H,
      shape1 = alpha / H + gamma,
      shape2 = 1 + (1 - gamma)
    )

    # Protect log(tau) in alpha update.
    tau_safe <- pmax(tau, .Machine$double.xmin)

    ## ------------------------------------------------------------------------
    ## 10. Update alpha | tau.
    ##
    ## Product_h Beta(tau_h | alpha/H,1) gives
    ## alpha | tau ~ Gamma(
    ##   a_alpha + H,
    ##   b_alpha - mean(log tau_h)
    ## )
    ## under the shape-rate convention.
    ## ------------------------------------------------------------------------
    alpha_rate <- hyper$b_alpha - mean(log(tau_safe))

    alpha <- rgamma(
      1,
      shape = hyper$a_alpha + H,
      rate = alpha_rate
    )
    alpha <- max(alpha, 1e-12)

    ## ------------------------------------------------------------------------
    ## Store retained draw.
    ## ------------------------------------------------------------------------
    if (iter %in% keep_iter) {

      keep_pos <- keep_pos + 1L

      Lambda_save[keep_pos, , ] <- Lambda
      gamma_save[keep_pos, ] <- gamma
      phi_save[keep_pos, , ] <- phi
      theta_save[keep_pos, ] <- theta
      tau_save[keep_pos, ] <- tau

      kappa_save[keep_pos] <- kappa
      alpha_save[keep_pos] <- alpha
      xi2_save[keep_pos, ] <- xi2
      Hplus_save[keep_pos] <- sum(gamma)
    }

    if (
      progress &&
      (iter == 1L || iter %% progress_every == 0L || iter == n_iter)
    ) {
      cat(
        sprintf(
          "iter %d/%d | H+ = %d | alpha = %.3f | kappa = %.4f\n",
          iter, n_iter, sum(gamma), alpha, kappa
        )
      )
    }
  }

  list(
    Lambda = Lambda_save,
    gamma = gamma_save,
    phi = phi_save,
    theta = theta_save,
    tau = tau_save,
    kappa = kappa_save,
    alpha = alpha_save,
    xi2 = xi2_save,
    Hplus = Hplus_save,
    prior = list(
      a0 = hyper$a0,
      b0 = hyper$b0,
      a1 = hyper$a1,
      b1 = hyper$b1
    ),
    hyper = hyper,
    Y_mean = Y_mean,
    settings = list(
      H = H,
      n_iter = n_iter,
      burn = burn,
      thin = thin,
      seed = seed,
      center = center
    )
  )
}

## ---- optional simple diagnostics ---------------------------------------------

esp_trace_summary <- function(fit) {
  data.frame(
    draw = seq_along(fit$alpha),
    Hplus = fit$Hplus,
    alpha = fit$alpha,
    kappa = fit$kappa
  )
}

esp_posterior_summary <- function(fit) {
  list(
    Hplus_prob = prop.table(table(fit$Hplus)),
    alpha = quantile(fit$alpha, c(0.025, 0.5, 0.975)),
    kappa = quantile(fit$kappa, c(0.025, 0.5, 0.975)),
    factor_activation = colMeans(fit$gamma)
  )
}
