#!/usr/bin/env Rscript

## Fit the small synthetic data set with the full C++ PCM--PK MCMC sweep.
## Use --smoke for a short execution check; omit it for the longer example.

args_full <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_full[grepl("^--file=", args_full)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg)) else getwd()
archive_root <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
options(pcm.online.resource.root = archive_root)
Sys.setenv(PCM_OR1_ROOT = archive_root)

args <- commandArgs(trailingOnly = TRUE)
smoke <- "--smoke" %in% args
unknown <- setdiff(args, "--smoke")
if (length(unknown)) stop("Unknown argument(s): ", paste(unknown, collapse = ", "))

if (!requireNamespace("Rcpp", quietly = TRUE)) stop("Install the Rcpp package.")
source(file.path(archive_root, "R", "mcmc_sampler.R"))
if (!isTRUE(pcm_pk_load_cpp(verbose = FALSE))) {
  stop("The C++ sampler could not be compiled. Check your Rcpp/compiler setup.")
}

data_file <- file.path(archive_root, "data", "generated", "small_pcm_pk_example.rds")
if (!file.exists(data_file)) stop("Run example/01_generate_data.R first.")
example_data <- readRDS(data_file)

settings <- if (smoke) {
  list(niter = 100L, nburn = 50L, thin = 5L, nchains = 2L)
} else {
  list(niter = 30000L, nburn = 15000L, thin = 15L, nchains = 4L)
}

fit <- fit_pcm_pk_cpp(
  Y = example_data$Y,
  Kvec = example_data$Kvec,
  iter = settings$niter,
  warmup = settings$nburn,
  thin = settings$thin,
  nchains = settings$nchains,
  D = 2L,
  control = list(
    rcpp_verbose = FALSE,
    gamma_prior_sd = 1.5,
    gamma_update = "slice",
    gamma_updates = 1L,
    joint_scale_move = TRUE,
    joint_scale_scale = 0.10,
    progress = !smoke,
    progress_interval = 500L
  ),
  seed = 20260830L
)

stopifnot(
  inherits(fit, "pcm_pk_fit"),
  identical(fit$interaction_type, "PK"),
  fit$meta$N == nrow(example_data$Y),
  fit$meta$I == ncol(example_data$Y),
  length(fit$chains) == settings$nchains,
  all(fit$meta$engine == "Rcpp full PK MCMC sweep")
)

mode <- if (smoke) "smoke" else "full"
output_dir <- file.path(archive_root, "results", "example", mode)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
fit_file <- file.path(output_dir, "fit_cpp.rds")
saveRDS(fit, fit_file, compress = "xz")

write.csv(
  data.frame(
    mode = mode,
    N = fit$meta$N,
    I = fit$meta$I,
    K = max(fit$meta$Kvec),
    D = fit$meta$D,
    niter = settings$niter,
    nburn = settings$nburn,
    thin = settings$thin,
    nchains = settings$nchains,
    retained_draws_per_chain = (settings$niter - settings$nburn) / settings$thin,
    engine = paste(unique(fit$meta$engine), collapse = "; "),
    stringsAsFactors = FALSE
  ),
  file.path(output_dir, "run_settings.csv"),
  row.names = FALSE
)

message("PASS: C++ sampler completed. Fit: ", fit_file)
if (smoke) message("Smoke mode tests execution only; it is not a convergence run.")
