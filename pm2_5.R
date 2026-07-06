library(tidyverse)
library(parallel)
library(QRSubsets)
library(rstan)
library(MASS)
library(rqPen)
rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())
stan_file <- "simulation_v1_f.stan"
mymodel <- stan_model(file = stan_file)

## Setup
p_default <- 20
G_fixed <- 3
TAU_default <- c(0.01, 0.10, 0.25, 0.50, 0.75, 0.90, 0.99)
alpha_default <- 450
SNR_default <- 0.5
n_best_default <- 10

## Helper functions
check_loss <- function(y, qhat, tau) {
  u <- y - qhat
  u * (tau - (u < 0))
}

selection_metrics <- function(true_support, beta_hat, tol = 1e-8) {
  est_support <- as.integer(abs(beta_hat) > tol)
  TP <- sum(true_support == 1 & est_support == 1)
  TN <- sum(true_support == 0 & est_support == 0)
  FP <- sum(true_support == 0 & est_support == 1)
  FN <- sum(true_support == 1 & est_support == 0)
  tibble(TP = TP,TN = TN,FP = FP,FN = FN,
    TPR = if ((TP + FN) > 0) TP / (TP + FN) else NA_real_,
    TNR = if ((TN + FP) > 0) TN / (TN + FP) else NA_real_,
    FPR = if ((FP + TN) > 0) FP / (FP + TN) else NA_real_,
    FNR = if ((FN + TP) > 0) FN / (FN + TP) else NA_real_)
}

build_grade_params <- function(G = G_fixed) {
  list(gamma_g = seq(-2, 2, length.out = G),
       xi_g = seq(-0.05, 0.05, length.out = G))
}

pretty_method_name <- function(x) {
  dplyr::recode(x,naive = "Naive",correct = "Corrected",
    qrsubsets = "QR Subsets",rqpen_re = "rqPen",true = "True")
}

mcse_mean <- function(x, conf_level = 0.95) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n == 0) {
    return(tibble(mean_value = NA_real_,sd_value = NA_real_,
      n_rep = 0L,mcse = NA_real_,lower = NA_real_,upper = NA_real_))
  }
  z <- qnorm((1 + conf_level) / 2)
  m <- mean(x)
  s <- if (n > 1) stats::sd(x) else 0
  se <- s / sqrt(n)
  tibble(mean_value = m,sd_value = s,n_rep = n,mcse = se,
    lower = m - z * se,upper = m + z * se)
}

summarise_metric_with_mcse <- function(df,
                                       group_cols,
                                       value_col = "value",
                                       conf_level = 0.95) {
  value_sym <- rlang::sym(value_col)
  df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) %>%
    dplyr::summarise(stats = list(mcse_mean(!!value_sym, conf_level = conf_level)),
      .groups = "drop") %>%
    tidyr::unnest(stats)
}

format_mean_mcse <- function(mean_value, mcse, digits = 3) {
  paste0(formatC(mean_value, format = "f", digits = digits),
    " (",
    formatC(mcse, format = "f", digits = digits),")")
}

## Data-generating process
DGP <- function(N, G, p, seed,
                alpha, SNR, sigma_a,
                gamma, xi,
                gamma_g, xi_g) {
  set.seed(seed)
  Sigma_X <- diag(p)
  X <- mvrnorm(n = N, mu = rep(0, p), Sigma = Sigma_X)
  sigma <- sqrt(as.numeric(t(gamma) %*% Sigma_X %*% gamma) / SNR)
  X <- scale(X)
  a <- rnorm(N, mean = 0, sd = sigma_a)
  X_times_gamma <- X %*% gamma
  X_times_xi <- X %*% xi
  mu_true <- matrix(NA_real_, N, G)
  sigma_true <- matrix(NA_real_, N, G)
  Y_true <- matrix(NA_real_, N, G)
  eps <- matrix(NA_real_, N, G)
  for (g in seq_len(G)) {
    mu_true[, g] <- alpha + gamma_g[g] + X_times_gamma
    sigma_true[, g] <- sigma * exp(xi_g[g] + X_times_xi / 2)
    eps[, g] <- rnorm(N, mean = 0, sd = sigma_true[, g])
    Y_true[, g] <- mu_true[, g] + a + eps[, g]
  }
  list(N = N,p = p,G = G,X = X,Y_true = Y_true,a_true = a,mu_true = mu_true,
    sigma_true = sigma_true,eps = eps,Sigma_X = Sigma_X,sigma = sigma,SNR = SNR)
}

## A list of estimators involved
## True quantiles
compute_true_quantiles <- function(mu_true, sigma_true, a_true, TAU) {
  q <- qnorm(TAU)
  G_obs <- ncol(mu_true)
  out <- vector("list", length(TAU))
  for (t in seq_along(TAU)) {
    out[[t]] <- vector("list", G_obs)
    for (g in seq_len(G_obs)) {
      out[[t]][[g]] <- mu_true[, g] + a_true + q[t] * sigma_true[, g]
    }
  }
  out
}

## Naive & Corrected
fit_naive_corrected_estimators <- function(dat,alpha_hat,sigma_hat,sigma_a_hat,
                                           gamma_g_hat,gamma_hat,xi_g_hat,
                                           xi_hat,a_hat,TAU) {
  N_obs <- dat$N
  G_obs <- dat$G
  q <- qnorm(TAU)
  mu_hat <- matrix(NA_real_, nrow = N_obs, ncol = G_obs)
  sigma2_hat_ig <- matrix(NA_real_, nrow = N_obs, ncol = G_obs)
  X_gamma_hat <- as.vector(dat$X %*% gamma_hat)
  X_xi_hat <- as.vector(dat$X %*% xi_hat)
  for (g in seq_len(G_obs)) {
    mu_hat[, g] <- alpha_hat + gamma_g_hat[g] + X_gamma_hat
    sigma2_hat_ig[, g] <- (sigma_hat * exp(xi_g_hat[g] + X_xi_hat / 2))^2
  }
  w_hat_ig <- 1 / sigma2_hat_ig
  W_hat_i <- rowSums(w_hat_ig)
  b_hat_ig <- matrix(NA_real_, nrow = N_obs, ncol = G_obs)
  s2_hat_ig <- matrix(NA_real_, nrow = N_obs, ncol = G_obs)
  for (g in seq_len(G_obs)) {
    b_hat_ig[, g] <- 1 + 1 / (sigma_a_hat^2 * W_hat_i)
    s2_hat_ig[, g] <- pmax(sigma2_hat_ig[, g] - 1 / W_hat_i, 1e-10)
  }
  naive_Q <- vector("list", length(TAU))
  correct_Q <- vector("list", length(TAU))
  for (t in seq_along(TAU)) {
    naive_Q[[t]] <- vector("list", G_obs)
    correct_Q[[t]] <- vector("list", G_obs)
    for (g in seq_len(G_obs)) {
      naive_Q[[t]][[g]] <- mu_hat[, g] + a_hat + q[t] * sqrt(sigma2_hat_ig[, g])
      correct_Q[[t]][[g]] <- mu_hat[, g] + b_hat_ig[, g] * a_hat + q[t] * sqrt(s2_hat_ig[, g])
    }
  }
  list(mu_hat = mu_hat,sigma2_hat_ig = sigma2_hat_ig,w_hat_ig = w_hat_ig,
    W_hat_i = W_hat_i,b_hat_ig = b_hat_ig,s2_hat_ig = s2_hat_ig,
    naive_Q = naive_Q,correct_Q = correct_Q)
}

## QR Subsets, see https://github.com/jfeldman396/QRSubsets
fit_qrsubsets_by_grade <- function(dat,TAU,n_best,alpha_draws,sigma_draws,
                                   gamma_g_draws,gamma_draws,xi_g_draws,
                                   xi_draws,XX,a_hat,b_hat_ig,s2_hat_ig,
                                   sigma2_hat_ig) {
  N_obs <- dat$N
  G_obs <- dat$G
  M <- length(alpha_draws)
  q <- qnorm(TAU)
  gamma_X_draws <- gamma_draws %*% t(dat$X)
  xiXt_draws <- xi_draws %*% t(dat$X)
  alpha_gamma_g <- sweep(gamma_g_draws, 1, alpha_draws, `+`)
  hat_sigma_ig_draws <- array(NA_real_, dim = c(M, N_obs, G_obs))
  for (g in seq_len(G_obs)) {
    shift_g <- matrix(xi_g_draws[, g], nrow = M, ncol = N_obs)
    hat_sigma_ig_draws[, , g] <- sigma_draws * exp(shift_g + xiXt_draws / 2)
  }
  QRSubsets_correct <- vector("list", length(TAU))
  QRSubsets_beta_small <- vector("list", length(TAU))
  for (t in seq_along(TAU)) {
    QRSubsets_correct[[t]] <- vector("list", G_obs)
    QRSubsets_beta_small[[t]] <- vector("list", G_obs)
    for (g in seq_len(G_obs)) {
      hat_mu_ig_draws <- sweep(gamma_X_draws, 1, alpha_gamma_g[, g], `+`)
      centered_Q_draws <- hat_mu_ig_draws + q[t] * hat_sigma_ig_draws[, , g]
      bb <- branch_and_bound(Q_hat_tau = colMeans(centered_Q_draws),XX = XX,
        n_best = n_best)
      acc <- accept_family_tau(post_Q_tau = centered_Q_draws,XX = XX,
        indicators = bb,eps_level = 0.05)
      QRSubsets_beta_small[[t]][[g]] <- as.numeric(acc$beta_hat_small)
      Delta_i <- q[t] * (sqrt(s2_hat_ig[, g]) - sqrt(sigma2_hat_ig[, g]))
      tilde_a_i <- b_hat_ig[, g] * a_hat
      QRSubsets_correct[[t]][[g]] <- tilde_a_i + Delta_i +
        as.vector(XX %*% QRSubsets_beta_small[[t]][[g]])
    }
  }
  list(qrsubsets_beta = QRSubsets_beta_small,qrsubsets_Q = QRSubsets_correct)
}

## rqPen estimator. How it works:
## 1) fit Y_ig = beta0 + a_i to estimate student heterogeneity
## 2) subtract a_hat_i from each Y_ig
## 3) for each tau and grade g, fit a regular penalized QR
##    with check loss, aLASSO penalty, and 5-fold CV
## 4) final estimator is a_hat_i + beta0_g(tau) + x_i'beta_g(tau)
estimate_student_effects <- function(Y_mat) {
  beta0_hat <- mean(Y_mat)
  a_hat <- rowMeans(Y_mat) - beta0_hat
  list(beta0_hat = beta0_hat,a_hat = a_hat)
}
fit_rqpen_adjusted_by_grade <- function(dat,TAU,penalty = "aLASSO",
                                        nfolds = 5,coef_tol = 1e-8,
                                        save_cv_objects = TRUE) {
  G_obs <- dat$G
  Y_mat <- dat$Y_true
  X <- dat$X
  XX <- cbind(1, X)
  re_out <- estimate_student_effects(Y_mat)
  beta0_re_hat <- re_out$beta0_hat
  a_hat_vec <- re_out$a_hat
  Y_adjusted <- sweep(Y_mat, 1, a_hat_vec, `-`)
  RQPen_beta <- vector("list", length(TAU))
  RQPen_intercept <- vector("list", length(TAU))
  RQPen_beta_x <- vector("list", length(TAU))
  RQPen_support <- vector("list", length(TAU))
  RQPen_cvfit <- vector("list", length(TAU))
  RQPen_Q <- vector("list", length(TAU))
  for (t in seq_along(TAU)) {
    tau_val <- TAU[t]
    RQPen_beta[[t]] <- vector("list", G_obs)
    RQPen_intercept[[t]] <- numeric(G_obs)
    RQPen_beta_x[[t]] <- vector("list", G_obs)
    RQPen_support[[t]] <- vector("list", G_obs)
    RQPen_cvfit[[t]] <- vector("list", G_obs)
    RQPen_Q[[t]] <- vector("list", G_obs)
    for (g in seq_len(G_obs)) {
      cv_fit <- rq.pen.cv(x = X,y = Y_adjusted[, g],tau = tau_val,
        penalty = penalty,nfolds = nfolds)
      beta_hat <- as.numeric(coef(cv_fit, cvmin = TRUE))
      beta_x_hat <- beta_hat[-1]
      RQPen_beta[[t]][[g]] <- beta_hat
      RQPen_intercept[[t]][g] <- beta_hat[1]
      RQPen_beta_x[[t]][[g]] <- beta_x_hat
      RQPen_support[[t]][[g]] <- as.integer(abs(beta_x_hat) > coef_tol)
      RQPen_cvfit[[t]][[g]] <- if (save_cv_objects) cv_fit else NULL
      RQPen_Q[[t]][[g]] <- a_hat_vec + as.vector(XX %*% beta_hat)
    }
  }
  list(
    beta0_re_hat = beta0_re_hat, a_hat = a_hat_vec, RQPen_beta = RQPen_beta,
    RQPen_intercept = RQPen_intercept, RQPen_beta_x = RQPen_beta_x,
    RQPen_support = RQPen_support, RQPen_cvfit = RQPen_cvfit,
    RQPen_Q = RQPen_Q)
}

## Train/test split
make_row_split <- function(N, train_frac = 0.8, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n_train <- floor(train_frac * N)
  train_id <- sort(sample.int(N, size = n_train, replace = FALSE))
  test_id <- setdiff(seq_len(N), train_id)
  list(train_id = train_id, test_id = test_id)
}

subset_dgp <- function(dat, idx) {
  out <- dat
  out$N <- length(idx)
  out$X <- dat$X[idx, , drop = FALSE]
  out$Y_true <- dat$Y_true[idx, , drop = FALSE]
  out$a_true <- dat$a_true[idx]
  out$mu_true <- dat$mu_true[idx, , drop = FALSE]
  out$sigma_true <- dat$sigma_true[idx, , drop = FALSE]
  out$eps <- dat$eps[idx, , drop = FALSE]
  out
}

fit_stan_and_extract <- function(dat,seed,stan_chains = 1,
                                 stan_cores = 1,stan_warmup = 1500,stan_iter = 3000,
                                 stan_refresh = 0,adapt_delta = 0.9,
                                 max_treedepth = 10) {
  stan_data <- list(N = dat$N,p = dat$p,G = dat$G,X = dat$X,Y = dat$Y_true)
  fit <- rstan::sampling(object = mymodel,data = stan_data,
    seed = seed,chains = stan_chains,cores = stan_cores,warmup = stan_warmup,
    iter = stan_iter,refresh = stan_refresh,
    control = list(adapt_delta = adapt_delta,max_treedepth = max_treedepth))
  draws_list <- rstan::extract(
    fit,pars = c("alpha", "sigma", "sigma_a", "gamma_g", "gamma", "xi_g", "xi", "a"),
    permuted = TRUE)
  alpha_draws <- as.vector(draws_list$alpha)
  sigma_draws <- as.vector(draws_list$sigma)
  sigma_a_draws <- as.vector(draws_list$sigma_a)
  gamma_g_draws <- as.matrix(draws_list$gamma_g)
  gamma_draws <- as.matrix(draws_list$gamma)
  xi_g_draws <- as.matrix(draws_list$xi_g)
  xi_draws <- as.matrix(draws_list$xi)
  a_draws <- as.matrix(draws_list$a)
  list(
    fit = fit,draws = list(alpha_draws = alpha_draws,
      sigma_draws = sigma_draws,sigma_a_draws = sigma_a_draws,
      gamma_g_draws = gamma_g_draws,
      gamma_draws = gamma_draws,xi_g_draws = xi_g_draws,xi_draws = xi_draws,
      a_draws = a_draws),
    summaries = list(alpha_hat = mean(alpha_draws),
      sigma_hat = mean(sigma_draws),sigma_a_hat = mean(sigma_a_draws),
      a_hat = colMeans(a_draws),gamma_g_hat = colMeans(gamma_g_draws),
      gamma_hat = colMeans(gamma_draws),xi_g_hat = colMeans(xi_g_draws),
      xi_hat = colMeans(xi_draws)))
}


predict_qrsubsets_by_grade <- function(dat,TAU,XX,
                                       a_hat,qrsubsets_beta,b_hat_ig,s2_hat_ig,
                                       sigma2_hat_ig) {
  G_obs <- dat$G
  q <- qnorm(TAU)
  QRSubsets_correct <- vector("list", length(TAU))
  for (t in seq_along(TAU)) {
    QRSubsets_correct[[t]] <- vector("list", G_obs)
    for (g in seq_len(G_obs)) {
      Delta_i <- q[t] * (sqrt(s2_hat_ig[, g]) - sqrt(sigma2_hat_ig[, g]))
      tilde_a_i <- b_hat_ig[, g] * a_hat
      QRSubsets_correct[[t]][[g]] <- tilde_a_i + Delta_i +
        as.vector(XX %*% qrsubsets_beta[[t]][[g]])
    }
  }
  QRSubsets_correct
}

fit_rqpen_adjusted_by_grade_train_test <- function(dat_train,
                                                   dat_test,
                                                   TAU,
                                                   a_hat_train,
                                                   a_hat_test,
                                                   penalty = "aLASSO",
                                                   nfolds = 5,
                                                   coef_tol = 1e-8,
                                                   save_cv_objects = TRUE) {
  G_obs <- dat_train$G
  X_train <- dat_train$X
  X_test <- dat_test$X
  XX_train <- cbind(1, X_train)
  XX_test <- cbind(1, X_test)

  ## rqPen coefficients are trained only on the training rows, after
  ## removing the same Stan-based student effects used by the plug-in
  ## estimators.  Test predictions add back the test-row a_hat computed
  ## from the Stan plug-in components; no rqPen refit is done on test rows.
  Y_adjusted_train <- sweep(dat_train$Y_true, 1, a_hat_train, `-`)

  RQPen_beta <- vector("list", length(TAU))
  RQPen_intercept <- vector("list", length(TAU))
  RQPen_beta_x <- vector("list", length(TAU))
  RQPen_support <- vector("list", length(TAU))
  RQPen_cvfit <- vector("list", length(TAU))
  RQPen_Q_train <- vector("list", length(TAU))
  RQPen_Q_test <- vector("list", length(TAU))

  for (t in seq_along(TAU)) {
    tau_val <- TAU[t]
    RQPen_beta[[t]] <- vector("list", G_obs)
    RQPen_intercept[[t]] <- numeric(G_obs)
    RQPen_beta_x[[t]] <- vector("list", G_obs)
    RQPen_support[[t]] <- vector("list", G_obs)
    RQPen_cvfit[[t]] <- vector("list", G_obs)
    RQPen_Q_train[[t]] <- vector("list", G_obs)
    RQPen_Q_test[[t]] <- vector("list", G_obs)
    for (g in seq_len(G_obs)) {
      cv_fit <- rq.pen.cv(
        x = X_train,
        y = Y_adjusted_train[, g],
        tau = tau_val,
        penalty = penalty,
        nfolds = nfolds
      )
      beta_hat <- as.numeric(coef(cv_fit, cvmin = TRUE))
      beta_x_hat <- beta_hat[-1]
      RQPen_beta[[t]][[g]] <- beta_hat
      RQPen_intercept[[t]][g] <- beta_hat[1]
      RQPen_beta_x[[t]][[g]] <- beta_x_hat
      RQPen_support[[t]][[g]] <- as.integer(abs(beta_x_hat) > coef_tol)
      RQPen_cvfit[[t]][[g]] <- if (save_cv_objects) cv_fit else NULL
      RQPen_Q_train[[t]][[g]] <- a_hat_train + as.vector(XX_train %*% beta_hat)
      RQPen_Q_test[[t]][[g]] <- a_hat_test + as.vector(XX_test %*% beta_hat)
    }
  }

  list(a_hat_train = a_hat_train,
    a_hat_test = a_hat_test,RQPen_beta = RQPen_beta,
    RQPen_intercept = RQPen_intercept,RQPen_beta_x = RQPen_beta_x,
    RQPen_support = RQPen_support,RQPen_cvfit = RQPen_cvfit,
    RQPen_Q_train = RQPen_Q_train,RQPen_Q_test = RQPen_Q_test
  )
}

compute_eval_metrics <- function(dat_eval,
                                 split_label,
                                 TAU,
                                 method_qhat_map,
                                 include_true = TRUE) {
  G_obs <- dat_eval$G
  n_methods <- length(method_qhat_map)
  calibration_df <- vector("list", G_obs * length(TAU) * n_methods)
  checkloss_df <- vector("list", G_obs * length(TAU) * n_methods)
  idx1 <- 1L
  idx2 <- 1L
  for (g in seq_len(G_obs)) {
    y_gt <- dat_eval$Y_true[, g]
    for (t in seq_along(TAU)) {
      for (m in names(method_qhat_map)) {
        qhat <- method_qhat_map[[m]][[t]][[g]]
        calibration_df[[idx1]] <- tibble::tibble(
          split = split_label,method = m,grade = g,tau = TAU[t],
          value = mean(y_gt <= qhat))
        idx1 <- idx1 + 1L
        checkloss_df[[idx2]] <- tibble::tibble(
          split = split_label,
          method = m,
          grade = g,
          tau = TAU[t],
          value = mean(check_loss(y_gt, qhat, TAU[t]))
        )
        idx2 <- idx2 + 1L
      }
    }
  }

  list(calibration = dplyr::bind_rows(calibration_df),
    checkloss = dplyr::bind_rows(checkloss_df))
}

## Execute
run_one_sim <- function(N_val = 1000,
                        sigma_a_val = 20,
                        G = G_fixed,
                        seed = 123,
                        p = p_default,
                        TAU = TAU_default,
                        alpha = alpha_default,
                        SNR = SNR_default,
                        n_best = n_best_default,
                        stan_warmup = 1500,
                        stan_iter = 3000,
                        stan_chains = 1,
                        stan_cores = 1,
                        stan_refresh = 0,
                        adapt_delta = 0.9,
                        max_treedepth = 10,
                        train_frac = 0.8,
                        evaluate_test = TRUE,
                        test_a_strategy = c("rowmean_residual", "zero", "true"),
                        save_cv_objects = TRUE,
                        save_grade_posterior_draws = TRUE) {
  gamma <- c(rep(2, 6), rep(0, p - 6))
  xi <- c(rep(0.05, 6), rep(0, p - 6))
  true_support <- c(rep(1, 6), rep(0, p - 6))
  gp <- build_grade_params(G)
  gamma_g <- gp$gamma_g
  xi_g <- gp$xi_g
  dat_full <- DGP(
    N = N_val, G = G,p = p,seed = seed,alpha = alpha,
    SNR = SNR,sigma_a = sigma_a_val,gamma = gamma,xi = xi,
    gamma_g = gamma_g,xi_g = xi_g)
  split_ids <- make_row_split(dat_full$N, train_frac = train_frac, seed = seed + 99991L)
  dat_train <- subset_dgp(dat_full, split_ids$train_id)
  dat_test <- subset_dgp(dat_full, split_ids$test_id)
  N_obs <- dat_train$N
  G_obs <- dat_train$G
  XX_train <- cbind(Intercept = 1, dat_train$X)
  XX_test <- cbind(Intercept = 1, dat_test$X)

  stan_train <- fit_stan_and_extract(
    dat = dat_train,seed = seed,
    stan_chains = stan_chains,stan_cores = stan_cores,
    stan_warmup = stan_warmup,stan_iter = stan_iter,
    stan_refresh = stan_refresh,adapt_delta = adapt_delta,
    max_treedepth = max_treedepth)
  stan_test <- fit_stan_and_extract(
    dat = dat_test,seed = seed + 777331L,
    stan_chains = stan_chains,stan_cores = stan_cores,
    stan_warmup = stan_warmup,stan_iter = stan_iter,
    stan_refresh = stan_refresh,adapt_delta = adapt_delta,
    max_treedepth = max_treedepth)
  train_draws <- stan_train$draws
  train_sum <- stan_train$summaries
  test_draws <- stan_test$draws
  test_sum <- stan_test$summaries
  alpha_draws_train <- train_draws$alpha_draws
  sigma_draws_train <- train_draws$sigma_draws
  gamma_g_draws_train <- train_draws$gamma_g_draws
  gamma_draws_train <- train_draws$gamma_draws
  xi_g_draws_train <- train_draws$xi_g_draws
  xi_draws_train <- train_draws$xi_draws
  alpha_draws_test <- test_draws$alpha_draws
  sigma_draws_test <- test_draws$sigma_draws
  gamma_g_draws_test <- test_draws$gamma_g_draws
  gamma_draws_test <- test_draws$gamma_draws
  xi_g_draws_test <- test_draws$xi_g_draws
  xi_draws_test <- test_draws$xi_draws
  a_hat_train <- train_sum$a_hat
  a_hat_test <- test_sum$a_hat
  true_Q_test <- compute_true_quantiles(
    mu_true = dat_test$mu_true,
    sigma_true = dat_test$sigma_true,
    a_true = dat_test$a_true,
    TAU = TAU
  )

  nc_train <- fit_naive_corrected_estimators(
    dat = dat_train,
    alpha_hat = train_sum$alpha_hat,
    sigma_hat = train_sum$sigma_hat,
    sigma_a_hat = train_sum$sigma_a_hat,
    gamma_g_hat = train_sum$gamma_g_hat,
    gamma_hat = train_sum$gamma_hat,
    xi_g_hat = train_sum$xi_g_hat,
    xi_hat = train_sum$xi_hat,
    a_hat = a_hat_train,
    TAU = TAU
  )

  ## Test-side naive/corrected estimators are built from the TEST Stan fit.
  ## This gives Qhat^test using test-side alpha/gamma/xi/sigma/a components.
  nc_test <- fit_naive_corrected_estimators(
    dat = dat_test,
    alpha_hat = test_sum$alpha_hat,
    sigma_hat = test_sum$sigma_hat,
    sigma_a_hat = test_sum$sigma_a_hat,
    gamma_g_hat = test_sum$gamma_g_hat,
    gamma_hat = test_sum$gamma_hat,
    xi_g_hat = test_sum$xi_g_hat,
    xi_hat = test_sum$xi_hat,
    a_hat = a_hat_test,
    TAU = TAU
  )

  qr_test <- fit_qrsubsets_by_grade(
    dat = dat_test,TAU = TAU,n_best = n_best,
    alpha_draws = alpha_draws_test,
    sigma_draws = sigma_draws_test,
    gamma_g_draws = gamma_g_draws_test,
    gamma_draws = gamma_draws_test,
    xi_g_draws = xi_g_draws_test,
    xi_draws = xi_draws_test,
    XX = XX_test,
    a_hat = a_hat_test,
    b_hat_ig = nc_test$b_hat_ig,
    s2_hat_ig = nc_test$s2_hat_ig,
    sigma2_hat_ig = nc_test$sigma2_hat_ig)
  qr_train <- fit_qrsubsets_by_grade(
    dat = dat_train,TAU = TAU,n_best = n_best,
    alpha_draws = alpha_draws_train,
    sigma_draws = sigma_draws_train,
    gamma_g_draws = gamma_g_draws_train,
    gamma_draws = gamma_draws_train,
    xi_g_draws = xi_g_draws_train,
    xi_draws = xi_draws_train,
    XX = XX_train,
    a_hat = a_hat_train,
    b_hat_ig = nc_train$b_hat_ig,
    s2_hat_ig = nc_train$s2_hat_ig,
    sigma2_hat_ig = nc_train$sigma2_hat_ig)

  ## rqPen: train grade g on training rows for grade g, then
  ## evaluate grade g on held-out test rows for the same grade.
  rq_out <- fit_rqpen_adjusted_by_grade_train_test(
    dat_train = dat_train,dat_test = dat_test,TAU = TAU,
    a_hat_train = a_hat_train,a_hat_test = a_hat_test,
    penalty = "aLASSO",nfolds = 5,
    save_cv_objects = save_cv_objects)

  ## -------------------------------------------------------
  ## Evaluation metrics: train and test rows
  ## -------------------------------------------------------
  method_qhat_train <- list(
    true = compute_true_quantiles(
      mu_true = dat_train$mu_true,
      sigma_true = dat_train$sigma_true,
      a_true = dat_train$a_true,
      TAU = TAU),
    naive = nc_train$naive_Q,
    correct = nc_train$correct_Q,
    qrsubsets = qr_train$qrsubsets_Q,
    rqpen_re = rq_out$RQPen_Q_train)
  
  method_qhat_test <- list(
    true = true_Q_test,
    naive = nc_test$naive_Q,
    correct = nc_test$correct_Q,
    qrsubsets = qr_test$qrsubsets_Q,
    rqpen_re = rq_out$RQPen_Q_test)
  
  ## remove NULL methods (train QRSubsets currently unavailable)
  method_qhat_train <- method_qhat_train[!sapply(method_qhat_train, is.null)]
  metric_train <- compute_eval_metrics(dat_eval = dat_train,
    split_label = "train",TAU = TAU,
    method_qhat_map = method_qhat_train)
  metric_test <- compute_eval_metrics(dat_eval = dat_test,
    split_label = "test",TAU = TAU,
    method_qhat_map = method_qhat_test)
  calibration_df <- dplyr::bind_rows(
    metric_train$calibration,
    metric_test$calibration)
  checkloss_df <- dplyr::bind_rows(
    metric_train$checkloss,
    metric_test$checkloss)

  ## Selection metrics: rqPen selection is from training rqPen; QRSubsets selection is from the test-side QRSubsets fit.
  selection_df <- vector("list", G_obs * length(TAU) * 2)
  idx3 <- 1L
  for (g in seq_len(G_obs)) {
    for (t in seq_along(TAU)) {
      out_qr <- selection_metrics(true_support, qr_test$qrsubsets_beta[[t]][[g]][-1])
      selection_df[[idx3]] <- tibble::tibble(
        method = "qrsubsets",grade = g,
        tau = TAU[t],TPR = out_qr$TPR,TNR = out_qr$TNR,
        FPR = out_qr$FPR,FNR = out_qr$FNR)
      idx3 <- idx3 + 1L
      out_rq <- selection_metrics(true_support, rq_out$RQPen_beta_x[[t]][[g]])
      selection_df[[idx3]] <- tibble::tibble(
        method = "rqpen_re",grade = g,tau = TAU[t],
        TPR = out_rq$TPR,TNR = out_rq$TNR,FPR = out_rq$FPR,
        FNR = out_rq$FNR)
      idx3 <- idx3 + 1L
    }
  }
  grade_posterior_draws <- NULL
  if (save_grade_posterior_draws) {
    grade_posterior_draws <- list(
      train = list(
        gamma_g_draws = gamma_g_draws_train,
        xi_g_draws = xi_g_draws_train),
      test = list(
        gamma_g_draws = gamma_g_draws_test,
        xi_g_draws = xi_g_draws_test))
  }

  list(calibration = calibration_df,
    checkloss = checkloss_df,
    selection = dplyr::bind_rows(selection_df),
    split_ids = split_ids,
    test_a_strategy = test_a_strategy,

    ## rqPen pieces
    rqpen_a_hat_train = rq_out$a_hat_train,
    rqpen_a_hat_test = rq_out$a_hat_test,
    rqpen_beta = rq_out$RQPen_beta,
    rqpen_intercept = rq_out$RQPen_intercept,
    rqpen_beta_x = rq_out$RQPen_beta_x,
    rqpen_support = rq_out$RQPen_support,
    rqpen_cvfit = rq_out$RQPen_cvfit,
    rqpen_Q_train = rq_out$RQPen_Q_train,
    rqpen_Q_test = rq_out$RQPen_Q_test,

    ## QRSubsets pieces
    qrsubsets_beta = qr_test$qrsubsets_beta,
    qrsubsets_Q_train = qr_train$qrsubsets_Q,
    qrsubsets_Q_test = qr_test$qrsubsets_Q,

    ## Stan summaries
    stan_components = list(
      train = train_sum,
      test = test_sum
    ),

    grade_posterior_draws = grade_posterior_draws,
    corrected_components = list(
      train = list(
        mu_hat = nc_train$mu_hat,
        sigma2_hat_ig = nc_train$sigma2_hat_ig,
        w_hat_ig = nc_train$w_hat_ig,
        W_hat_i = nc_train$W_hat_i,
        b_hat_ig = nc_train$b_hat_ig,
        s2_hat_ig = nc_train$s2_hat_ig,
        naive_Q = nc_train$naive_Q,
        correct_Q = nc_train$correct_Q,
        true_Q = NULL),
      test = list(
        mu_hat = nc_test$mu_hat,
        sigma2_hat_ig = nc_test$sigma2_hat_ig,
        w_hat_ig = nc_test$w_hat_ig,
        W_hat_i = nc_test$W_hat_i,
        b_hat_ig = nc_test$b_hat_ig,
        s2_hat_ig = nc_test$s2_hat_ig,
        naive_Q = nc_test$naive_Q,
        correct_Q = nc_test$correct_Q,
        true_Q = true_Q_test)))
}


## Parallel simulation study
## Design varies only in N or sigma_a
## The following parts of the code are written with the assistance of ChatGPT.
run_simulation_study_parallel <- function(n_rep = 200,
                                          vary = c("N", "sigma_a"),
                                          values,
                                          fixed_N = 1000,
                                          fixed_sigma_a = 20,
                                          G = G_fixed,
                                          p = p_default,
                                          TAU = TAU_default,
                                          alpha = alpha_default,
                                          SNR = SNR_default,
                                          n_best = n_best_default,
                                          base_seed = 1000,
                                          stan_warmup = 1500,
                                          stan_iter = 3000,
                                          stan_chains = 1,
                                          stan_cores = 1,
                                          stan_refresh = 0,
                                          adapt_delta = 0.95,
                                          max_treedepth = 10,
                                          n_workers = max(1, parallel::detectCores() - 2),
                                          save_file = NULL,
                                          keep_details = TRUE,
                                          save_cv_objects = FALSE,
                                          save_grade_posterior_draws = FALSE,
                                          train_frac = 0.8,
                                          evaluate_test = TRUE,
                                          test_a_strategy = c("rowmean_residual", "zero", "true")) {
  vary <- match.arg(vary)
  test_a_strategy <- match.arg(test_a_strategy)

  jobs <- vector("list", length(values) * n_rep)
  counter <- 1L

  for (val in values) {
    for (rep_id in seq_len(n_rep)) {
      N_val <- fixed_N
      sigma_a_val <- fixed_sigma_a

      if (vary == "N") N_val <- val
      if (vary == "sigma_a") sigma_a_val <- val

      jobs[[counter]] <- list(
        counter = counter,
        rep_id = rep_id,
        val = val,
        N_val = N_val,
        sigma_a_val = sigma_a_val,
        G = G,
        seed = base_seed + counter
      )
      counter <- counter + 1L
    }
  }

  cl <- parallel::makeCluster(n_workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  parallel::clusterEvalQ(cl, {
    library(tidyverse)
    library(QRSubsets)
    library(rstan)
    library(MASS)
    library(rqPen)
    rstan_options(auto_write = TRUE)
    options(mc.cores = 1)
    NULL
  })

  parallel::clusterExport(
    cl,
    varlist = c(
      "mymodel",
      "G_fixed", "p_default", "TAU_default", "alpha_default", "SNR_default", "n_best_default",
      "check_loss", "selection_metrics", "build_grade_params", "pretty_method_name",
      "mcse_mean", "summarise_metric_with_mcse", "format_mean_mcse",
      "compute_true_quantiles", "fit_naive_corrected_estimators",
      "estimate_student_effects", "fit_rqpen_adjusted_by_grade",
      "make_row_split", "subset_dgp", "fit_stan_and_extract",
      "predict_qrsubsets_by_grade", "fit_rqpen_adjusted_by_grade_train_test",
      "compute_eval_metrics", "fit_qrsubsets_by_grade", "DGP", "run_one_sim",
      "vary", "p", "TAU", "alpha", "SNR", "n_best",
      "stan_warmup", "stan_iter", "stan_chains", "stan_cores", "stan_refresh",
      "adapt_delta", "max_treedepth", "save_cv_objects", "save_grade_posterior_draws",
      "train_frac", "evaluate_test", "test_a_strategy"
    ),
    envir = environment()
  )

  out_list <- parallel::parLapply(cl, jobs, function(job) {
    out <- run_one_sim(
      N_val = job$N_val,
      sigma_a_val = job$sigma_a_val,
      G = job$G,
      seed = job$seed,
      p = p,
      TAU = TAU,
      alpha = alpha,
      SNR = SNR,
      n_best = n_best,
      stan_warmup = stan_warmup,
      stan_iter = stan_iter,
      stan_chains = stan_chains,
      stan_cores = stan_cores,
      stan_refresh = stan_refresh,
      adapt_delta = adapt_delta,
      max_treedepth = max_treedepth,
      train_frac = train_frac,
      evaluate_test = evaluate_test,
      test_a_strategy = test_a_strategy,
      save_cv_objects = save_cv_objects,
      save_grade_posterior_draws = save_grade_posterior_draws
    )

    basic_out <- list(
      calibration = out$calibration %>%
        mutate(
          rep = job$rep_id,
          vary = vary,
          setting_value = job$val,
          N = job$N_val,
          sigma_a = job$sigma_a_val
        ),
      checkloss = out$checkloss %>%
        mutate(
          rep = job$rep_id,
          vary = vary,
          setting_value = job$val,
          N = job$N_val,
          sigma_a = job$sigma_a_val
        ),
      selection = out$selection %>%
        mutate(
          rep = job$rep_id,
          vary = vary,
          setting_value = job$val,
          N = job$N_val,
          sigma_a = job$sigma_a_val
        )
    )

    if (keep_details) {
      basic_out$details <- list(
        rep = job$rep_id,
        vary = vary,
        setting_value = job$val,
        N = job$N_val,
        sigma_a = job$sigma_a_val,

        rqpen_a_hat_train = out$rqpen_a_hat_train,
        rqpen_a_hat_test = out$rqpen_a_hat_test,
        rqpen_beta = out$rqpen_beta,
        rqpen_intercept = out$rqpen_intercept,
        rqpen_beta_x = out$rqpen_beta_x,
        rqpen_support = out$rqpen_support,
        rqpen_cvfit = out$rqpen_cvfit,
        rqpen_Q_train = out$rqpen_Q_train,
        rqpen_Q_test = out$rqpen_Q_test,

        qrsubsets_beta = out$qrsubsets_beta,
        qrsubsets_Q_train = out$qrsubsets_Q_train,
        qrsubsets_Q_test = out$qrsubsets_Q_test,

        stan_components = out$stan_components,
        grade_posterior_draws = out$grade_posterior_draws,
        corrected_components = out$corrected_components
      )
    }

    basic_out
  })

  sim_out <- list(
    calibration = bind_rows(lapply(out_list, `[[`, "calibration")),
    checkloss = bind_rows(lapply(out_list, `[[`, "checkloss")),
    selection = bind_rows(lapply(out_list, `[[`, "selection"))
  )

  if (keep_details) {
    sim_out$details <- lapply(out_list, `[[`, "details")
  }

  if (!is.null(save_file)) saveRDS(sim_out, file = save_file)

  sim_out
}

## ---------------------------------------------------------
## Summaries
## ---------------------------------------------------------
summarize_simulation <- function(sim_out, conf_level = 0.95) {
  metric_group_cols <- c("split", "vary", "setting_value", "N", "sigma_a", "method", "grade", "tau")
  base_group_cols <- c("vary", "setting_value", "N", "sigma_a", "method", "grade", "tau")

  calibration_summary <- summarise_metric_with_mcse(
    df = sim_out$calibration,
    group_cols = metric_group_cols,
    value_col = "value",
    conf_level = conf_level
  )

  checkloss_summary <- summarise_metric_with_mcse(
    df = sim_out$checkloss,
    group_cols = metric_group_cols,
    value_col = "value",
    conf_level = conf_level
  )

  selection_summary <- sim_out$selection %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(base_group_cols))) %>%
    dplyr::summarise(
      TPR_mean = mean(TPR, na.rm = TRUE),
      TPR_sd = sd(TPR, na.rm = TRUE),
      TPR_n = sum(is.finite(TPR)),
      TPR_mcse = TPR_sd / sqrt(TPR_n),
      TNR_mean = mean(TNR, na.rm = TRUE),
      TNR_sd = sd(TNR, na.rm = TRUE),
      TNR_n = sum(is.finite(TNR)),
      TNR_mcse = TNR_sd / sqrt(TNR_n),
      FPR_mean = mean(FPR, na.rm = TRUE),
      FPR_sd = sd(FPR, na.rm = TRUE),
      FPR_n = sum(is.finite(FPR)),
      FPR_mcse = FPR_sd / sqrt(FPR_n),
      FNR_mean = mean(FNR, na.rm = TRUE),
      FNR_sd = sd(FNR, na.rm = TRUE),
      FNR_n = sum(is.finite(FNR)),
      FNR_mcse = FNR_sd / sqrt(FNR_n),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      z = qnorm((1 + conf_level) / 2),
      TPR_lower = TPR_mean - z * TPR_mcse,
      TPR_upper = TPR_mean + z * TPR_mcse,
      TNR_lower = TNR_mean - z * TNR_mcse,
      TNR_upper = TNR_mean + z * TNR_mcse,
      FPR_lower = FPR_mean - z * FPR_mcse,
      FPR_upper = FPR_mean + z * FPR_mcse,
      FNR_lower = FNR_mean - z * FNR_mcse,
      FNR_upper = FNR_mean + z * FNR_mcse
    ) %>%
    dplyr::select(-z)

  list(
    calibration = calibration_summary,
    checkloss = checkloss_summary,
    selection = selection_summary
  )
}

## ---------------------------------------------------------
## Tables
## ---------------------------------------------------------
make_combined_table <- function(metric_df,
                                value_col = "mean_value",
                                mcse_col = "mcse",
                                methods_to_include = c("naive", "rqpen_re", "correct", "qrsubsets"),
                                tau_values = TAU_default,
                                digits = 3,
                                include_mcse = TRUE) {
  needed_cols <- c("method", "grade", "tau", value_col)
  if (include_mcse) needed_cols <- c(needed_cols, mcse_col)
  stopifnot(all(needed_cols %in% names(metric_df)))

  out <- metric_df %>%
    dplyr::filter(method %in% methods_to_include, tau %in% tau_values) %>%
    dplyr::mutate(
      method = factor(method, levels = methods_to_include),
      `Types of estimators` = pretty_method_name(as.character(method)),
      tau_label = paste0("tau_", sprintf("%.2f", tau))
    )

  if (include_mcse) {
    out <- out %>%
      dplyr::mutate(
        display_value = format_mean_mcse(
          mean_value = .data[[value_col]],
          mcse = .data[[mcse_col]],
          digits = digits
        )
      ) %>%
      dplyr::select(`Types of estimators`, Grade = grade, tau_label, value = display_value)
  } else {
    out <- out %>%
      dplyr::select(
        `Types of estimators`,
        Grade = grade,
        tau_label,
        value = dplyr::all_of(value_col)
      )
  }

  out %>%
    tidyr::pivot_wider(names_from = tau_label, values_from = value) %>%
    dplyr::arrange(`Types of estimators`, Grade) %>%
    {
      if (include_mcse) . else dplyr::mutate(., dplyr::across(dplyr::starts_with("tau_"), ~ round(.x, digits)))
    }
}

make_selection_table <- function(selection_df,
                                 methods_to_include = c("qrsubsets", "rqpen_re"),
                                 metric_cols = c(TPR = "TPR", TNR = "TNR", FPR = "FPR", FNR = "FNR"),
                                 tau_values = TAU_default,
                                 digits = 3) {
  needed_cols <- c("method", "grade", "tau", unname(metric_cols))
  stopifnot(all(needed_cols %in% names(selection_df)))

  selection_df %>%
    dplyr::filter(method %in% methods_to_include, tau %in% tau_values) %>%
    dplyr::select(method, grade, tau, dplyr::all_of(unname(metric_cols))) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(unname(metric_cols)),
      names_to = "metric_col",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      Method = pretty_method_name(method),
      Ratio = names(metric_cols)[match(metric_col, unname(metric_cols))],
      tau_label = paste0("tau_", sprintf("%.2f", tau))
    ) %>%
    dplyr::select(Method, Ratio, Grade = grade, tau_label, value) %>%
    tidyr::pivot_wider(names_from = tau_label, values_from = value) %>%
    dplyr::arrange(Method, Ratio, Grade) %>%
    dplyr::mutate(dplyr::across(dplyr::starts_with("tau_"), ~ round(.x, digits)))
}

## ---------------------------------------------------------
## Boxplots
## ---------------------------------------------------------
make_metric_boxplot <- function(sim_df,
                                metric_label = c("Calibration", "Check loss"),
                                N_val,
                                sigma_a_val,
                                split_keep = "test",
                                taus_keep = c(0.01, 0.50, 0.99),
                                methods_to_include = c("naive", "rqpen_re", "correct", "qrsubsets"),
                                use_notch = FALSE,
                                conf_level = 0.95,
                                show_mcse = TRUE,
                                show_tau_reference = TRUE) {
  metric_label <- match.arg(metric_label)

  plot_dat <- sim_df %>%
    dplyr::filter(
      split == split_keep,
      N == N_val,
      sigma_a == sigma_a_val,
      tau %in% taus_keep,
      method %in% methods_to_include
    ) %>%
    dplyr::mutate(
      tau_value = tau,
      tau = factor(
        tau,
        levels = taus_keep,
        labels = paste0("\u03C4 = ", taus_keep)
      ),
      method = factor(
        pretty_method_name(method),
        levels = pretty_method_name(methods_to_include)
      ),
      grade = factor(grade)
    )

  p <- ggplot(plot_dat, aes(x = value, y = method)) +
    geom_boxplot(notch = use_notch) +
    facet_grid(grade ~ tau, scales = "free_x") +
    labs(
      x = metric_label,
      y = NULL
    ) +
    theme_bw(base_size = 16) +
    theme(
      plot.title = element_text(size = 18),
      strip.text = element_text(size = 14),
      axis.text.x = element_text(size = 14),
      axis.title = element_text(size = 15)
    ) +
    labs(
      x = metric_label,
      y = "Method"
    )

  ## For calibration plots, add a vertical dotted target line in each tau facet.
  if (metric_label == "Calibration") {
    ref_dat <- plot_dat %>%
      dplyr::distinct(grade, tau, tau_value)
    p <- p +
      geom_vline(
        data = ref_dat,
        aes(xintercept = tau_value),
        linetype = "dotted",
        color = "red",
        linewidth = 2.0,
        inherit.aes = FALSE
      )
  }

  if (show_mcse) {
    z <- qnorm((1 + conf_level) / 2)

    overlay_dat <- plot_dat %>%
      dplyr::group_by(grade, tau, method) %>%
      dplyr::summarise(
        mean_value = mean(value, na.rm = TRUE),
        sd_value = sd(value, na.rm = TRUE),
        n_rep = sum(is.finite(value)),
        mcse = sd_value / sqrt(n_rep),
        lower = mean_value - z * mcse,
        upper = mean_value + z * mcse,
        .groups = "drop"
      )

    p <- p +
      geom_point(
        data = overlay_dat,
        aes(x = mean_value, y = method),
        inherit.aes = FALSE,
        size = 1.8,
        color = "black"
      )
  }

  p
}

## ---------------------------------------------------------
## Example usage
## ---------------------------------------------------------
## Wrapped in if (FALSE) so source() does not automatically run the full study.

  ## 1) Vary N only
sim_N <- run_simulation_study_parallel(
    n_rep = 200,
    vary = "N",
    values = c(1000, 2000, 5000),
    fixed_sigma_a = 10,
    n_workers = max(1, parallel::detectCores() - 2),
    stan_warmup = 1500,
    stan_iter = 3000,
    stan_chains = 1,
    train_frac = 0.8,
    evaluate_test = TRUE,
    save_file = "sim_N_200_train_test.rds",
    keep_details = FALSE,
    save_cv_objects = FALSE,
    save_grade_posterior_draws = FALSE
  )

sum_N <- summarize_simulation(sim_N)

  ## 2) Vary sigma_a only
sim_sigma_a <- run_simulation_study_parallel(
    n_rep = 200,
    vary = "sigma_a",
    values = c(5, 15, 20),
    fixed_N = 1000,
    n_workers = max(1, parallel::detectCores() - 2),
    stan_warmup = 1500,
    stan_iter = 3000,
    stan_chains = 1,
    train_frac = 0.8,
    evaluate_test = TRUE,
    save_file = "sim_sigma_a_200_train_test.rds",
    keep_details = FALSE,
    save_cv_objects = FALSE,
    save_grade_posterior_draws = FALSE
  )

sum_sigma_a <- summarize_simulation(sim_sigma_a)

  ## 3) Test-set boxplots, matching the figure style
sim_sigma_a <- readRDS("sim_sigma_a_200_train_test.rds")
make_metric_boxplot(
    sim_sigma_a$calibration,
    metric_label = "Calibration",
    N_val = 1000,
    sigma_a_val =20,
    split_keep = "train")

make_metric_boxplot(
    sim_sigma_a$checkloss,
    metric_label = "Check loss",
    N_val = 1000,
    sigma_a_val = 20,
    split_keep = "test")

sim_N <- readRDS("sim_N_200_test.rds")
make_metric_boxplot(
  sim_N$calibration,
  metric_label = "Calibration",
  N_val = 5000,
  sigma_a_val = 10,
  split_keep = "test"
)

make_metric_boxplot(
  sim_N$checkloss,
  metric_label = "Check loss",
  N_val = 5000,
  sigma_a_val = 10,
  split_keep = "test"
)
