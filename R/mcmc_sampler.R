# PK-only R interface for the self-contained C++ sampler in
# src/pcm_pk_mcmc.cpp. Categories are stored internally as 1,...,K.

`%||%` <- function(a, b) if (is.null(a)) b else a

# Compile the single exported PK MCMC sweep. This online resource is a script
# collection, so Rcpp::sourceCpp() is used instead of an R package build.
pcm_pk_load_cpp <- function(verbose = FALSE) {
  required_arguments <- c(
    "Y", "Kvec", "theta", "beta", "slope", "slope_estimate",
    "z", "wk", "gamma", "iter", "warmup", "thin",
    "gamma_prior", "gamma_prior_sd", "progress", "progress_interval",
    "chain_id"
  )
  has_current_sampler <- function() {
    if (!exists("pcm_pk_run_chain_cpp", envir = globalenv(), mode = "function")) {
      return(FALSE)
    }
    sampler <- get("pcm_pk_run_chain_cpp", envir = globalenv(), mode = "function")
    all(required_arguments %in% names(formals(sampler)))
  }
  if (has_current_sampler()) return(TRUE)

  if (!requireNamespace("Rcpp", quietly = TRUE)) {
    if (verbose) message("Rcpp is not installed.")
    return(FALSE)
  }
  archive_root <- getOption(
    "pcm.online.resource.root",
    Sys.getenv("PCM_OR1_ROOT", unset = ".")
  )
  cpp_file <- file.path(archive_root, "src", "pcm_pk_mcmc.cpp")
  if (!file.exists(cpp_file)) {
    if (verbose) message("Cannot find ", cpp_file, ".")
    return(FALSE)
  }

  compiled <- tryCatch({
    Rcpp::sourceCpp(
      cpp_file,
      env = globalenv(),
      verbose = verbose,
      rebuild = FALSE
    )
    TRUE
  }, error = function(e) {
    if (verbose) message("Rcpp compilation failed: ", conditionMessage(e))
    FALSE
  })
  compiled && has_current_sampler()
}

pcm_pk_validate_data <- function(Y, Kvec = NULL) {
  Y <- as.matrix(Y)
  storage.mode(Y) <- "integer"
  if (!length(Y) || nrow(Y) < 1L || ncol(Y) < 1L) {
    stop("Y must be a non-empty person-by-item matrix.")
  }
  if (is.null(Kvec)) {
    if (any(vapply(seq_len(ncol(Y)), function(i) all(is.na(Y[, i])), logical(1)))) {
      stop("Supply Kvec when an item contains only missing responses.")
    }
    Kvec <- apply(Y, 2L, max, na.rm = TRUE)
  }
  Kvec <- as.integer(Kvec)
  if (length(Kvec) != ncol(Y) || anyNA(Kvec) || any(Kvec < 2L)) {
    stop("Kvec must contain one integer of at least 2 for each item.")
  }
  for (i in seq_len(ncol(Y))) {
    observed <- Y[!is.na(Y[, i]), i]
    if (length(observed) && any(!observed %in% seq_len(Kvec[i]))) {
      stop(sprintf("Item %d has responses outside 1:Kvec[%d].", i, i))
    }
  }
  obs <- which(!is.na(Y), arr.ind = TRUE)
  list(
    Y = Y,
    N = nrow(Y),
    I = ncol(Y),
    Kvec = Kvec,
    Kmax = max(Kvec),
    obs_index = data.frame(
      obs = seq_len(nrow(obs)),
      j = obs[, 1L],
      i = obs[, 2L],
      y = Y[obs],
      row.names = NULL
    )
  )
}

pcm_pk_default_control <- function() {
  list(
    theta_scale = 0.25,
    beta_scale = 0.20,
    z_scale = 0.20,
    wk_scale = 0.15,
    gamma_scale = 0.20,
    gamma_upper = Inf,
    gamma_prior_sd = 1.5,
    adapt = TRUE,
    adapt_offset = 10,
    adapt_exponent = 0.6,
    target_scalar = 0.44,
    target_block = 0.234,
    wk_diag_adapt = TRUE,
    wk_diag_adapt_epsilon = 0.05,
    gamma_update = "slice",
    gamma_updates = 1L,
    gamma_slice_max_steps = 100L,
    joint_scale_move = TRUE,
    joint_scale_scale = 0.10,
    joint_scale_updates = 1L,
    progress = FALSE,
    progress_interval = 500L,
    rcpp_verbose = FALSE
  )
}

pcm_pk_merge_control <- function(control = NULL) {
  defaults <- pcm_pk_default_control()
  if (!is.null(control)) {
    unknown <- setdiff(names(control), names(defaults))
    if (length(unknown)) {
      stop("Unknown control option(s): ", paste(unknown, collapse = ", "))
    }
  }
  out <- if (is.null(control)) defaults else modifyList(defaults, control)

  positive <- c(
    "theta_scale", "beta_scale", "z_scale", "wk_scale", "gamma_scale",
    "gamma_prior_sd", "adapt_offset", "adapt_exponent", "target_scalar",
    "target_block", "wk_diag_adapt_epsilon", "joint_scale_scale"
  )
  for (name in positive) {
    if (length(out[[name]]) != 1L || !is.finite(out[[name]]) || out[[name]] <= 0) {
      stop("control$", name, " must be a positive finite number.")
    }
  }
  if (is.finite(out$gamma_upper) && out$gamma_upper <= 0) {
    stop("control$gamma_upper must be positive or Inf.")
  }
  if (out$target_scalar >= 1 || out$target_block >= 1) {
    stop("Target acceptance rates must lie in (0, 1).")
  }
  out$gamma_update <- match.arg(out$gamma_update, c("slice", "rw"))
  integer_positive <- c(
    "gamma_updates", "gamma_slice_max_steps", "joint_scale_updates",
    "progress_interval"
  )
  for (name in integer_positive) {
    value <- as.integer(out[[name]])
    if (length(value) != 1L || is.na(value) || value < 1L) {
      stop("control$", name, " must be a positive integer.")
    }
    out[[name]] <- value
  }
  out$adapt <- isTRUE(out$adapt)
  out$wk_diag_adapt <- isTRUE(out$wk_diag_adapt)
  out$joint_scale_move <- isTRUE(out$joint_scale_move)
  out$progress <- isTRUE(out$progress)
  out$rcpp_verbose <- isTRUE(out$rcpp_verbose)
  out
}

pcm_pk_init_state <- function(dat, D = 2L) {
  D <- as.integer(D)
  if (length(D) != 1L || is.na(D) || D < 1L) {
    stop("D must be a positive integer.")
  }
  beta <- matrix(0, nrow = dat$I, ncol = dat$Kmax)
  for (i in seq_len(dat$I)) {
    beta[i, 2:dat$Kvec[i]] <- stats::rnorm(dat$Kvec[i] - 1L, 0, 0.3)
  }
  theta <- stats::rnorm(dat$N, 0, 0.5)
  z <- matrix(stats::rnorm(dat$N * D), nrow = dat$N, ncol = D)
  gamma <- max(abs(stats::rnorm(1L, 0.5, 0.2)), 1e-6)
  wk <- array(0, dim = c(dat$I, dat$Kmax, D))
  for (i in seq_len(dat$I)) {
    center <- stats::rnorm(D)
    for (k in seq_len(dat$Kvec[i])) {
      wk[i, k, ] <- center + stats::rnorm(D, 0, 0.4)
    }
    if (dat$Kvec[i] < dat$Kmax) {
      for (k in (dat$Kvec[i] + 1L):dat$Kmax) wk[i, k, ] <- center
    }
  }
  list(
    theta = theta,
    beta = beta,
    z = z,
    wk = wk,
    gamma = gamma
  )
}

pcm_pk_run_chain <- function(Y, Kvec = NULL, D = 2L,
                             iter = 2000L, warmup = floor(iter / 2), thin = 1L,
                             control = NULL, seed = 123L, chain_id = 1L) {
  dat <- pcm_pk_validate_data(Y, Kvec)
  control <- pcm_pk_merge_control(control)
  iter <- as.integer(iter)
  warmup <- as.integer(warmup)
  thin <- as.integer(thin)
  chain_id <- as.integer(chain_id)
  if (anyNA(c(iter, warmup, thin, chain_id)) || iter < 2L || warmup < 0L ||
      warmup >= iter || thin < 1L || chain_id < 1L) {
    stop("Require iter >= 2, 0 <= warmup < iter, thin >= 1, and chain_id >= 1.")
  }
  if (floor((iter - warmup) / thin) < 1L) {
    stop("No posterior draws would be retained.")
  }
  set.seed(as.integer(seed))
  if (!pcm_pk_load_cpp(verbose = control$rcpp_verbose)) {
    stop("The PK C++ sampler could not be compiled. Check Rcpp and the compiler.")
  }
  state <- pcm_pk_init_state(dat, D)
  if (is.finite(control$gamma_upper)) {
    state$gamma <- min(state$gamma, control$gamma_upper / 2)
  }

  result <- pcm_pk_run_chain_cpp(
    Y = dat$Y,
    Kvec = dat$Kvec,
    theta = as.numeric(state$theta),
    beta = state$beta + 0,
    slope = rep(1, dat$I),
    slope_estimate = rep(FALSE, dat$I),
    z = state$z + 0,
    wk = state$wk + 0,
    gamma = state$gamma,
    iter = iter,
    warmup = warmup,
    thin = thin,
    theta_scale = control$theta_scale,
    beta_scale = control$beta_scale,
    slope_scale = 0.15,
    slope_prior_mean = 0,
    slope_prior_sd = 1,
    z_scale = control$z_scale,
    wk_scale = control$wk_scale,
    gamma_scale = control$gamma_scale,
    gamma_upper = control$gamma_upper,
    gamma_prior = "half_normal",
    gamma_prior_sd = control$gamma_prior_sd,
    gamma_ss_mu = c(-5, 0),
    gamma_ss_sd = c(0.5, 0.75),
    gamma_ss_omega_prior = c(1, 1),
    gamma_ss_init_s = 1L,
    gamma_ss_init_omega = NA_real_,
    adapt = control$adapt,
    adapt_offset = control$adapt_offset,
    adapt_exponent = control$adapt_exponent,
    target_scalar = control$target_scalar,
    target_block = control$target_block,
    wk_diag_adapt = control$wk_diag_adapt,
    wk_diag_adapt_epsilon = control$wk_diag_adapt_epsilon,
    gamma_update = control$gamma_update,
    gamma_updates = control$gamma_updates,
    gamma_slice_max_steps = control$gamma_slice_max_steps,
    joint_scale_move = control$joint_scale_move,
    joint_scale_scale = control$joint_scale_scale,
    joint_scale_updates = control$joint_scale_updates,
    save_log_lik = FALSE,
    progress = control$progress,
    progress_interval = control$progress_interval,
    chain_id = chain_id
  )
  list(
    chain_id = chain_id,
    samples = result$samples,
    acceptance = result$acceptance,
    adaptation = result$adaptation,
    engine = "Rcpp full PK MCMC sweep"
  )
}

fit_pcm_pk_cpp <- function(Y, Kvec = NULL, D = 2L,
                           iter = 2000L, warmup = floor(iter / 2), thin = 1L,
                           nchains = 1L, control = NULL, seed = 123L) {
  dat <- pcm_pk_validate_data(Y, Kvec)
  control <- pcm_pk_merge_control(control)
  nchains <- as.integer(nchains)
  if (length(nchains) != 1L || is.na(nchains) || nchains < 1L) {
    stop("nchains must be a positive integer.")
  }
  if (!pcm_pk_load_cpp(verbose = control$rcpp_verbose)) {
    stop("The PK C++ sampler could not be compiled. Check Rcpp and the compiler.")
  }
  chains <- lapply(seq_len(nchains), function(chain_id) {
    pcm_pk_run_chain(
      Y = dat$Y,
      Kvec = dat$Kvec,
      D = D,
      iter = iter,
      warmup = warmup,
      thin = thin,
      control = control,
      seed = as.integer(seed) + chain_id - 1L,
      chain_id = chain_id
    )
  })
  out <- list(
    model = "PCM_PK",
    interaction_type = "PK",
    D = as.integer(D),
    chains = chains,
    data_info = dat,
    control = control,
    priors = list(
      theta = "N(0, 1)",
      beta = "beta[i,1] = 0; beta[i,k>=2] ~ N(0, 5^2)",
      positions = "z[j,], wk[i,k,] ~ N_D(0, I_D)",
      gamma = sprintf("half-normal(0, %s^2)", control$gamma_prior_sd)
    ),
    meta = list(
      N = dat$N,
      I = dat$I,
      Kvec = dat$Kvec,
      Kmax = dat$Kmax,
      D = as.integer(D),
      iter = as.integer(iter),
      warmup = as.integer(warmup),
      thin = as.integer(thin),
      nchains = nchains,
      engine = vapply(chains, `[[`, character(1L), "engine")
    )
  )
  class(out) <- c("pcm_pk_fit", "list")
  out
}

# Matrix of sampled scalar parameters for convergence and posterior summaries.
# Fixed beta[i,1] anchors are included here and removed explicitly in step 03.
pcm_pk_scalar_chain_matrix <- function(chain) {
  samples <- chain$samples
  ndraw <- nrow(samples$theta)
  columns <- list()
  for (j in seq_len(ncol(samples$theta))) {
    columns[[sprintf("theta[%d]", j)]] <- samples$theta[, j]
  }
  beta_dim <- dim(samples$beta)
  for (i in seq_len(beta_dim[2L])) {
    for (k in seq_len(beta_dim[3L])) {
      columns[[sprintf("beta[%d,%d]", i, k)]] <- samples$beta[, i, k]
    }
  }
  columns[["gamma"]] <- samples$gamma
  as.matrix(as.data.frame(columns, check.names = FALSE))[seq_len(ndraw), , drop = FALSE]
}

pcm_pk_category_prob <- function(j, i, state, dat) {
  K <- dat$Kvec[i]
  eta <- numeric(K)
  for (k in 2:K) {
    d_previous <- sqrt(sum((state$z[j, ] - state$wk[i, k - 1L, ])^2))
    d_current <- sqrt(sum((state$z[j, ] - state$wk[i, k, ])^2))
    eta[k] <- state$theta[j] + state$beta[i, k] -
      state$gamma * (d_current - d_previous)
  }
  cumulative <- cumsum(eta)
  weights <- exp(cumulative - max(cumulative))
  weights / sum(weights)
}

pcm_pk_position_draws <- function(fit, absorb_gamma = TRUE,
                                  max_draws = NULL, min_gamma = 0,
                                  chain = NULL) {
  if (!inherits(fit, "pcm_pk_fit")) stop("fit must be a pcm_pk_fit object.")
  chain_ids <- seq_along(fit$chains)
  if (!is.null(chain)) {
    chain <- as.integer(chain)
    if (length(chain) != 1L || is.na(chain) || !chain %in% chain_ids) {
      stop("chain must identify one fitted chain.")
    }
    chain_ids <- chain
  }
  offsets <- c(0L, cumsum(vapply(
    fit$chains,
    function(x) length(x$samples$gamma),
    integer(1L)
  )))
  draw_index <- do.call(rbind, lapply(chain_ids, function(chain_id) {
    data.frame(
      chain = chain_id,
      chain_draw = seq_along(fit$chains[[chain_id]]$samples$gamma),
      global_draw = offsets[chain_id] +
        seq_along(fit$chains[[chain_id]]$samples$gamma)
    )
  }))
  if (!is.null(max_draws) && nrow(draw_index) > max_draws) {
    set.seed(1L)
    draw_index <- draw_index[sort(sample(seq_len(nrow(draw_index)), max_draws)), ]
  }

  z_draws <- list()
  wk_draws <- list()
  draw_info <- list()
  gamma <- numeric()
  for (row in seq_len(nrow(draw_index))) {
    chain_id <- draw_index$chain[row]
    draw <- draw_index$chain_draw[row]
    samples <- fit$chains[[chain_id]]$samples
    gamma_draw <- samples$gamma[draw]
    if (!is.finite(gamma_draw) || gamma_draw < min_gamma) next
    multiplier <- if (isTRUE(absorb_gamma)) gamma_draw else 1
    z <- matrix(
      samples$z[draw, , , drop = FALSE],
      nrow = fit$data_info$N,
      ncol = fit$D
    ) * multiplier
    wk_array <- array(
      samples$wk[draw, , , , drop = FALSE],
      dim = c(fit$data_info$I, fit$data_info$Kmax, fit$D)
    )
    wk <- matrix(NA_real_, nrow = sum(fit$data_info$Kvec), ncol = fit$D)
    position <- 0L
    for (i in seq_len(fit$data_info$I)) {
      for (k in seq_len(fit$data_info$Kvec[i])) {
        position <- position + 1L
        wk[position, ] <- wk_array[i, k, ] * multiplier
      }
    }
    if (!all(is.finite(z)) || !all(is.finite(wk))) next
    z_draws[[length(z_draws) + 1L]] <- z
    wk_draws[[length(wk_draws) + 1L]] <- wk
    gamma <- c(gamma, gamma_draw)
    draw_info[[length(draw_info) + 1L]] <- data.frame(
      chain = chain_id,
      chain_draw = draw,
      global_draw = draw_index$global_draw[row],
      gamma = gamma_draw
    )
  }
  if (!length(z_draws)) stop("No usable position draws found.")
  list(
    z = z_draws,
    wk = wk_draws,
    gamma = gamma,
    meta = list(
      draw_info = do.call(rbind, draw_info),
      wk_map = data.frame(
        item = rep(seq_len(fit$data_info$I), times = fit$data_info$Kvec),
        cat = unlist(lapply(fit$data_info$Kvec, seq_len)),
        row.names = NULL
      )
    )
  )
}

pcm_pk_internal_procrustes <- function(z_draws, wk_draws, reference,
                                       allow_reflection = TRUE) {
  target <- rbind(z_draws[[reference]], wk_draws[[reference]])
  aligned_z <- vector("list", length(z_draws))
  aligned_wk <- vector("list", length(wk_draws))
  for (draw in seq_along(z_draws)) {
    configuration <- rbind(z_draws[[draw]], wk_draws[[draw]])
    centered <- scale(configuration, center = TRUE, scale = FALSE)
    target_centered <- scale(target, center = TRUE, scale = FALSE)
    decomposition <- svd(t(centered) %*% target_centered)
    rotation <- decomposition$u %*% t(decomposition$v)
    if (!isTRUE(allow_reflection) && det(rotation) < 0) {
      decomposition$v[, ncol(decomposition$v)] <-
        -decomposition$v[, ncol(decomposition$v)]
      rotation <- decomposition$u %*% t(decomposition$v)
    }
    aligned <- sweep(centered %*% rotation, 2L, colMeans(target), "+")
    n_person <- nrow(z_draws[[draw]])
    aligned_z[[draw]] <- aligned[seq_len(n_person), , drop = FALSE]
    aligned_wk[[draw]] <- aligned[-seq_len(n_person), , drop = FALSE]
  }
  list(z = aligned_z, wk = aligned_wk)
}

pcm_pk_procrustes <- function(fit, absorb_gamma = TRUE,
                              max_draws = NULL, min_gamma = 0,
                              chain = NULL,
                              ref_rule = c("max_gamma", "first"),
                              allow_reflection = TRUE,
                              keep_draws = FALSE) {
  ref_rule <- match.arg(ref_rule)
  draws <- pcm_pk_position_draws(
    fit,
    absorb_gamma = absorb_gamma,
    max_draws = max_draws,
    min_gamma = min_gamma,
    chain = chain
  )
  reference <- if (identical(ref_rule, "max_gamma")) {
    which.max(draws$gamma)
  } else {
    1L
  }
  aligned <- pcm_pk_internal_procrustes(
    draws$z,
    draws$wk,
    reference = reference,
    allow_reflection = allow_reflection
  )
  out <- list(
    mean_z = Reduce(`+`, aligned$z) / length(aligned$z),
    mean_wk = Reduce(`+`, aligned$wk) / length(aligned$wk),
    ref_draw = reference,
    absorbed_gamma = isTRUE(absorb_gamma),
    allowed_reflection = isTRUE(allow_reflection),
    method = paste0("internal:", ref_rule),
    wk_map = draws$meta$wk_map,
    meta = draws$meta
  )
  if (isTRUE(keep_draws)) {
    out$aligned_z <- aligned$z
    out$aligned_w <- aligned$wk
  }
  out
}
