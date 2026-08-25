#!/usr/bin/env Rscript

## Post-process a PCM--PK fit:
##   1. scalar-parameter posterior summaries and R-hat/ESS;
##   2. convergence summaries for invariant fitted quantities;
##   3. rigid Procrustes alignment of latent-position draws;
##   4. posterior summaries and secondary diagnostics for aligned coordinates.

args_full <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_full[grepl("^--file=", args_full)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg)) else getwd()
archive_root <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
options(pcm.online.resource.root = archive_root)
Sys.setenv(PCM_OR1_ROOT = archive_root)

args <- commandArgs(trailingOnly = TRUE)
smoke <- "--smoke" %in% args
allow_unconverged <- "--allow-unconverged" %in% args
unknown <- setdiff(args, c("--smoke", "--allow-unconverged"))
if (length(unknown)) stop("Unknown argument(s): ", paste(unknown, collapse = ", "))
if (!requireNamespace("posterior", quietly = TRUE)) {
  stop("Install the posterior package.")
}

source(file.path(archive_root, "R", "mcmc_sampler.R"))

mode <- if (smoke) "smoke" else "full"
data_file <- file.path(archive_root, "data", "generated", "small_pcm_pk_example.rds")
fit_file <- file.path(archive_root, "results", "example", mode, "fit_cpp.rds")
if (!file.exists(data_file)) stop("Run example/01_generate_data.R first.")
if (!file.exists(fit_file)) {
  stop("Run example/02_fit_cpp.R", if (smoke) " --smoke" else "", " first.")
}
example_data <- readRDS(data_file)
fit <- readRDS(fit_file)
if (!inherits(fit, "pcm_pk_fit")) stop("The saved object is not a PK C++ fit.")
raw_fit <- fit
output_dir <- file.path(archive_root, "results", "example", mode, "postprocess")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

summarize_chain_matrices <- function(chain_matrices) {
  if (length(chain_matrices) < 2L) stop("At least two chains are required.")
  nr <- vapply(chain_matrices, nrow, integer(1L))
  nc <- vapply(chain_matrices, ncol, integer(1L))
  if (length(unique(nr)) != 1L || length(unique(nc)) != 1L) {
    stop("All chains must have the same dimensions.")
  }
  variable_names <- colnames(chain_matrices[[1L]])
  if (!all(vapply(chain_matrices, function(x) {
    identical(colnames(x), variable_names)
  }, logical(1L)))) stop("All chains must contain the same variables.")

  draws_array <- array(
    NA_real_,
    dim = c(nr[1L], length(chain_matrices), nc[1L]),
    dimnames = list(
      iteration = NULL,
      chain = paste0("chain", seq_along(chain_matrices)),
      variable = variable_names
    )
  )
  for (chain_id in seq_along(chain_matrices)) {
    draws_array[, chain_id, ] <- chain_matrices[[chain_id]]
  }
  diagnostics <- as.data.frame(posterior::summarise_draws(
    posterior::as_draws_array(draws_array),
    "rhat", "ess_bulk", "ess_tail"
  ))

  pooled <- do.call(rbind, chain_matrices)
  quantiles <- t(apply(
    pooled,
    2L,
    stats::quantile,
    probs = c(0.025, 0.5, 0.975)
  ))
  data.frame(
    quantity = variable_names,
    mean = colMeans(pooled),
    sd = apply(pooled, 2L, stats::sd),
    q025 = quantiles[, 1L],
    median = quantiles[, 2L],
    q975 = quantiles[, 3L],
    Rhat = diagnostics$rhat[match(variable_names, diagnostics$variable)],
    ESS_bulk = diagnostics$ess_bulk[match(variable_names, diagnostics$variable)],
    ESS_tail = diagnostics$ess_tail[match(variable_names, diagnostics$variable)],
    row.names = NULL,
    check.names = FALSE
  )
}

## ---- 1. Scalar posterior summaries --------------------------------------

scalar_chains <- lapply(raw_fit$chains, function(chain) {
  x <- pcm_pk_scalar_chain_matrix(chain)
  keep <- startsWith(colnames(x), "theta[") |
    startsWith(colnames(x), "beta[") |
    colnames(x) == "gamma"
  x[, keep, drop = FALSE]
})
## beta[i,1] is fixed at zero for identification, so it is not a sampled step
## parameter and must be excluded from convergence summaries.
keep_sampled <- !grepl("^beta\\[[0-9]+,1\\]$", colnames(scalar_chains[[1L]]))
scalar_chains <- lapply(scalar_chains, function(x) x[, keep_sampled, drop = FALSE])
parameter_summary <- summarize_chain_matrices(scalar_chains)
names(parameter_summary)[names(parameter_summary) == "quantity"] <- "param"
parameter_summary$block <- ifelse(
  startsWith(parameter_summary$param, "theta["), "theta",
  ifelse(startsWith(parameter_summary$param, "beta["), "beta", "gamma")
)
parameter_summary$rhat_le_1_05 <- is.finite(parameter_summary$Rhat) &
  parameter_summary$Rhat <= 1.05

safe_max <- function(x) if (any(is.finite(x))) max(x, na.rm = TRUE) else NA_real_
safe_min <- function(x) if (any(is.finite(x))) min(x, na.rm = TRUE) else NA_real_
block_rows <- lapply(split(parameter_summary, parameter_summary$block), function(x) {
  data.frame(
    block = x$block[1L],
    parameters = nrow(x),
    max_rhat = safe_max(x$Rhat),
    min_ess_bulk = safe_min(x$ESS_bulk),
    min_ess_tail = safe_min(x$ESS_tail),
    parameters_rhat_above_1_05 = sum(!x$rhat_le_1_05),
    stringsAsFactors = FALSE
  )
})
convergence_by_block <- do.call(rbind, block_rows)
row.names(convergence_by_block) <- NULL

write.csv(
  parameter_summary,
  file.path(output_dir, "posterior_parameter_summary.csv"),
  row.names = FALSE
)
step_summary <- parameter_summary[parameter_summary$block == "beta", , drop = FALSE]
step_summary$param <- sub("^beta", "delta", step_summary$param)
beta_q025 <- step_summary$q025
beta_q975 <- step_summary$q975
step_summary$mean <- -step_summary$mean
step_summary$median <- -step_summary$median
step_summary$q025 <- -beta_q975
step_summary$q975 <- -beta_q025
step_summary$block <- "delta"
write.csv(
  step_summary,
  file.path(output_dir, "posterior_step_summary_delta.csv"),
  row.names = FALSE
)
write.csv(
  convergence_by_block,
  file.path(output_dir, "convergence_by_scalar_block.csv"),
  row.names = FALSE
)
sampler_health <- do.call(rbind, lapply(seq_along(raw_fit$chains), function(chain_id) {
  transform(raw_fit$chains[[chain_id]]$acceptance, chain = chain_id)
}))
sampler_health <- sampler_health[, c("chain", setdiff(names(sampler_health), "chain"))]
write.csv(
  sampler_health,
  file.path(output_dir, "sampler_health.csv"),
  row.names = FALSE
)

## ---- 2. Invariant fitted-quantity convergence ---------------------------
## Raw z and wk coordinates can rotate or reflect without changing the
## likelihood. Therefore convergence should also be checked using quantities
## invariant to those transformations: fitted log loss, Brier score, and the
## mean absolute adjacent interaction adjustment.

draw_state <- function(chain, draw, raw_fit) {
  s <- chain$samples
  N <- raw_fit$data_info$N
  I <- raw_fit$data_info$I
  Kmax <- raw_fit$data_info$Kmax
  D <- raw_fit$D
  list(
    theta = as.numeric(s$theta[draw, ]),
    beta = matrix(s$beta[draw, , , drop = TRUE], nrow = I, ncol = Kmax),
    gamma = as.numeric(s$gamma[draw]),
    z = matrix(s$z[draw, , , drop = TRUE], nrow = N, ncol = D),
    wk = array(s$wk[draw, , , , drop = TRUE], dim = c(I, Kmax, D))
  )
}

invariant_metrics_one_draw <- function(state, Y, Kvec) {
  N <- nrow(Y)
  I <- ncol(Y)
  dat_stub <- list(N = N, I = I, Kvec = Kvec, Kmax = max(Kvec), Y = Y)
  log_score <- numeric(N * I)
  brier <- numeric(N * I)
  delta <- numeric(sum((Kvec - 1L) * N))
  delta_names <- character(length(delta))
  obs <- 0L
  pos <- 0L
  for (j in seq_len(N)) {
    for (i in seq_len(I)) {
      obs <- obs + 1L
      p <- pcm_pk_category_prob(j, i, state, dat_stub)
      y <- Y[j, i]
      log_score[obs] <- -log(pmax(p[y], 1e-300))
      target <- numeric(Kvec[i])
      target[y] <- 1
      brier[obs] <- sum((target - p)^2)
      for (k in 2:Kvec[i]) {
        pos <- pos + 1L
        d_previous <- sqrt(sum((state$z[j, ] - state$wk[i, k - 1L, ])^2))
        d_current <- sqrt(sum((state$z[j, ] - state$wk[i, k, ])^2))
        delta[pos] <- -state$gamma * (d_current - d_previous)
        ## The last index is the displayed upper category: transition k-1 -> k
        ## for manuscript categories 0,...,K-1.
        delta_names[pos] <- sprintf("Delta[%d,%d,%d]", j, i, k - 1L)
      }
    }
  }
  names(delta) <- delta_names
  c(
    log_loss = mean(log_score),
    brier_score = mean(brier),
    mean_absolute_delta = mean(abs(delta)),
    delta
  )
}

invariant_chains <- lapply(raw_fit$chains, function(chain) {
  draws <- seq_along(chain$samples$gamma)
  first <- invariant_metrics_one_draw(
    draw_state(chain, draws[1L], raw_fit),
    example_data$Y,
    example_data$Kvec
  )
  out <- t(vapply(draws, function(draw) {
    result <- invariant_metrics_one_draw(
      draw_state(chain, draw, raw_fit),
      example_data$Y,
      example_data$Kvec
    )
    result[names(first)]
  }, numeric(length(first))))
  colnames(out) <- names(first)
  out
})

invariant_summary <- summarize_chain_matrices(invariant_chains)
invariant_summary$rhat_le_1_05 <- is.finite(invariant_summary$Rhat) &
  invariant_summary$Rhat <= 1.05
aggregate_summary <- invariant_summary[
  invariant_summary$quantity %in% c(
    "log_loss", "brier_score", "mean_absolute_delta"
  ),
  , drop = FALSE
]
delta_summary <- invariant_summary[
  startsWith(invariant_summary$quantity, "Delta["),
  , drop = FALSE
]
write.csv(
  aggregate_summary,
  file.path(output_dir, "posterior_invariant_aggregate_summary.csv"),
  row.names = FALSE
)
write.csv(
  delta_summary,
  file.path(output_dir, "posterior_delta_summary.csv"),
  row.names = FALSE
)

scalar_max_rhat <- safe_max(parameter_summary$Rhat)
invariant_max_rhat <- safe_max(invariant_summary$Rhat)
convergence_pass <- is.finite(scalar_max_rhat) &
  is.finite(invariant_max_rhat) &
  scalar_max_rhat <= 1.05 & invariant_max_rhat <= 1.05
write.csv(
  data.frame(
    threshold = 1.05,
    max_scalar_rhat = scalar_max_rhat,
    max_invariant_rhat = invariant_max_rhat,
    pass = convergence_pass
  ),
  file.path(output_dir, "convergence_gate.csv"),
  row.names = FALSE
)
if (!convergence_pass && !smoke && !allow_unconverged) {
  stop(
    "The R-hat convergence gate failed. Inspect the written diagnostics, ",
    "run longer chains, and rerun this script. Use --allow-unconverged only ",
    "to debug the alignment workflow."
  )
}

## ---- 3. Rigid Procrustes alignment --------------------------------------
## First multiply each draw's positions by its gamma draw. Distances are then
## expressed on the scale of the interaction contribution. This reporting
## reparameterization is distinct from Procrustes scaling. The internal method
## subsequently translates, rotates, and reflects each draw toward one
## reference draw, with no dilation. The reference orientation is arbitrary.

aligned <- pcm_pk_procrustes(
  raw_fit,
  absorb_gamma = TRUE,
  max_draws = NULL,
  ref_rule = "max_gamma",
  allow_reflection = TRUE,
  keep_draws = TRUE
)
stopifnot(
  identical(aligned$method, "internal:max_gamma"),
  isTRUE(aligned$absorbed_gamma),
  isTRUE(aligned$allowed_reflection),
  length(aligned$aligned_z) == length(aligned$aligned_w),
  length(aligned$aligned_z) > 0L
)

summarize_position_draws <- function(draws, labels) {
  position_array <- simplify2array(draws)
  if (length(dim(position_array)) != 3L || dim(position_array)[2L] != 2L) {
    stop("Expected a position-by-2-by-draw array after alignment.")
  }
  summarize_coordinate <- function(entity, dimension) {
    values <- position_array[entity, dimension, ]
    q <- unname(stats::quantile(values, c(0.025, 0.5, 0.975)))
    c(mean = mean(values), sd = stats::sd(values),
      q025 = q[1L], median = q[2L], q975 = q[3L])
  }
  x <- t(vapply(seq_len(dim(position_array)[1L]), summarize_coordinate,
                numeric(5L), dimension = 1L))
  y <- t(vapply(seq_len(dim(position_array)[1L]), summarize_coordinate,
                numeric(5L), dimension = 2L))
  data.frame(
    labels,
    x_mean = x[, "mean"], x_sd = x[, "sd"],
    x_q025 = x[, "q025"], x_median = x[, "median"], x_q975 = x[, "q975"],
    y_mean = y[, "mean"], y_sd = y[, "sd"],
    y_q025 = y[, "q025"], y_median = y[, "median"], y_q975 = y[, "q975"],
    row.names = NULL,
    check.names = FALSE
  )
}

person_positions <- summarize_position_draws(
  aligned$aligned_z,
  data.frame(person = seq_len(raw_fit$data_info$N))
)
category_positions <- summarize_position_draws(
  aligned$aligned_w,
  data.frame(
    item = aligned$wk_map$item,
    category_internal = aligned$wk_map$cat,
    category_display = aligned$wk_map$cat - 1L
  )
)
write.csv(
  person_positions,
  file.path(output_dir, "procrustes_person_positions.csv"),
  row.names = FALSE
)
write.csv(
  category_positions,
  file.path(output_dir, "procrustes_item_category_positions.csv"),
  row.names = FALSE
)

## ---- 4. Secondary convergence checks for aligned coordinates ------------
## These diagnostics are secondary to the invariant summaries above. Alignment
## removes the known reporting-orientation ambiguity, but it cannot repair weak
## information or poor mixing.

z_names <- unlist(lapply(seq_len(raw_fit$data_info$N), function(j) {
  sprintf("aligned_z[%d,%d]", j, seq_len(raw_fit$D))
}))
wk_names <- unlist(lapply(seq_len(nrow(aligned$wk_map)), function(r) {
  sprintf(
    "aligned_wk[%d,%d,%d]",
    aligned$wk_map$item[r],
    aligned$wk_map$cat[r],
    seq_len(raw_fit$D)
  )
}))
coordinate_matrix <- do.call(rbind, lapply(seq_along(aligned$aligned_z), function(draw) {
  c(as.vector(t(aligned$aligned_z[[draw]])),
    as.vector(t(aligned$aligned_w[[draw]])))
}))
colnames(coordinate_matrix) <- c(z_names, wk_names)
draw_info <- aligned$meta$draw_info
coordinate_chains <- lapply(sort(unique(draw_info$chain)), function(chain_id) {
  coordinate_matrix[draw_info$chain == chain_id, , drop = FALSE]
})
coordinate_summary <- summarize_chain_matrices(coordinate_chains)
coordinate_summary$block <- ifelse(
  startsWith(coordinate_summary$quantity, "aligned_z["),
  "aligned_z",
  "aligned_wk"
)
write.csv(
  coordinate_summary,
  file.path(output_dir, "convergence_aligned_coordinates.csv"),
  row.names = FALSE
)

aligned_block_rows <- lapply(
  split(coordinate_summary, coordinate_summary$block),
  function(x) data.frame(
    block = x$block[1L],
    coordinates = nrow(x),
    max_rhat = safe_max(x$Rhat),
    min_ess_bulk = safe_min(x$ESS_bulk),
    min_ess_tail = safe_min(x$ESS_tail),
    stringsAsFactors = FALSE
  )
)
aligned_convergence_by_block <- do.call(rbind, aligned_block_rows)
row.names(aligned_convergence_by_block) <- NULL
write.csv(
  aligned_convergence_by_block,
  file.path(output_dir, "convergence_aligned_coordinate_blocks.csv"),
  row.names = FALSE
)

message("Post-processing completed: ", output_dir)
message("Maximum scalar R-hat: ", signif(scalar_max_rhat, 4L))
message("Maximum invariant-summary R-hat: ", signif(invariant_max_rhat, 4L))
message(
  "Procrustes method: ", aligned$method,
  " (gamma-absorbed coordinates; rigid alignment with reflection; no dilation)"
)
if (smoke) {
  message("Smoke-mode diagnostics demonstrate the workflow only and should fail inferential gates.")
}
