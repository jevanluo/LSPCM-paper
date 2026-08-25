#!/usr/bin/env Rscript

## Generate a small fully synthetic PCM--PK data set.

args_full <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_full[grepl("^--file=", args_full)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg)) else getwd()
archive_root <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
source(file.path(archive_root, "R", "model_definition.R"))

persons <- make_random_person_sample(N = 60L, seed = 31415L)
item_bank <- make_random_pcm_pk_bank(
  I = 6L,
  K = 4L,
  position_seed = 31415L,
  magnitude_seed = 31415L,
  sign_seed = 31415L
)
example_data <- simulate_pcm_pk(
  bank = item_bank,
  persons = persons,
  gamma = 1,
  response_seed = 31415L
)
colnames(example_data$Y) <- sprintf("item_%02d", seq_len(ncol(example_data$Y)))
row.names(example_data$Y) <- NULL

stopifnot(
  identical(dim(example_data$Y), c(60L, 6L)),
  !anyNA(example_data$Y),
  all(example_data$Y %in% 1:4),
  all(vapply(seq_len(ncol(example_data$Y)), function(i) {
    all(tabulate(example_data$Y[, i], nbins = 4L) > 0L)
  }, logical(1)))
)

output_dir <- file.path(archive_root, "data", "generated")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
data_file <- file.path(output_dir, "small_pcm_pk_example.rds")
response_file <- file.path(output_dir, "small_pcm_pk_responses.csv")
saveRDS(example_data, data_file, compress = "xz")
write.csv(example_data$Y, response_file, row.names = FALSE, quote = FALSE)

message("Generated data: ", data_file)
message("Response-only view: ", response_file)
