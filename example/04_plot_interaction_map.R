#!/usr/bin/env Rscript

## Plot only the PCM--PK interaction map from the aligned posterior summaries
## written by example/03_postprocess.R. This script does not refit the model or
## repeat Procrustes alignment.

args_full <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_full[grepl("^--file=", args_full)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg)) else getwd()
archive_root <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)

args <- commandArgs(trailingOnly = TRUE)
smoke <- "--smoke" %in% args
allow_unconverged <- "--allow-unconverged" %in% args
unknown <- setdiff(args, c("--smoke", "--allow-unconverged"))
if (length(unknown)) stop("Unknown argument(s): ", paste(unknown, collapse = ", "))
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Install the ggplot2 package.")
}

mode <- if (smoke) "smoke" else "full"
postprocess_dir <- file.path(
  archive_root, "results", "example", mode, "postprocess"
)
person_file <- file.path(postprocess_dir, "procrustes_person_positions.csv")
category_file <- file.path(
  postprocess_dir, "procrustes_item_category_positions.csv"
)
gate_file <- file.path(postprocess_dir, "convergence_gate.csv")

needed_files <- c(person_file, category_file, gate_file)
if (any(!file.exists(needed_files))) {
  stop(
    "Run example/03_postprocess.R",
    if (smoke) " --smoke" else "",
    " before plotting."
  )
}

gate <- read.csv(gate_file, stringsAsFactors = FALSE)
if (!all(c("pass", "threshold") %in% names(gate)) || nrow(gate) != 1L) {
  stop("The convergence-gate file has an unexpected structure.")
}
convergence_pass <- isTRUE(as.logical(gate$pass[1L]))
if (!convergence_pass && !allow_unconverged) {
  stop(
    "The convergence gate did not pass. Run longer chains before plotting, ",
    "or use --allow-unconverged only to inspect the plotting workflow."
  )
}
if (!convergence_pass) {
  warning("Plotting an unconverged fit for workflow inspection only.")
}

persons <- read.csv(person_file, stringsAsFactors = FALSE)
categories <- read.csv(category_file, stringsAsFactors = FALSE)
person_columns <- c("person", "x_mean", "y_mean")
category_columns <- c("item", "category_display", "x_mean", "y_mean")
if (!all(person_columns %in% names(persons))) {
  stop("Person-position file is missing required columns: ",
       paste(setdiff(person_columns, names(persons)), collapse = ", "))
}
if (!all(category_columns %in% names(categories))) {
  stop("Item-category file is missing required columns: ",
       paste(setdiff(category_columns, names(categories)), collapse = ", "))
}
if (any(!is.finite(as.matrix(persons[, c("x_mean", "y_mean")]))) ||
    any(!is.finite(as.matrix(categories[, c("x_mean", "y_mean")]))) ) {
  stop("All plotted coordinates must be finite.")
}
if (anyDuplicated(persons$person) ||
    anyDuplicated(categories[, c("item", "category_display")])) {
  stop("Person and item-category identifiers must be unique.")
}

categories <- categories[order(categories$item, categories$category_display), ]
categories$category_factor <- factor(
  categories$category_display,
  levels = sort(unique(categories$category_display))
)
categories$label <- paste0("I", categories$item, ":", categories$category_display)
category_colors <- stats::setNames(
  grDevices::hcl.colors(nlevels(categories$category_factor), palette = "viridis"),
  levels(categories$category_factor)
)

plot_map <- ggplot2::ggplot() +
  ggplot2::geom_point(
    data = persons,
    ggplot2::aes(x = x_mean, y = y_mean),
    color = "grey55",
    alpha = 0.30,
    size = 1.15
  ) +
  ggplot2::geom_path(
    data = categories,
    ggplot2::aes(x = x_mean, y = y_mean, group = item),
    color = "grey70",
    linewidth = 0.40,
    alpha = 0.80
  ) +
  ggplot2::geom_point(
    data = categories,
    ggplot2::aes(x = x_mean, y = y_mean, fill = category_factor),
    shape = 21,
    color = "black",
    size = 3.0,
    stroke = 0.35
  ) +
  ggplot2::scale_fill_manual(values = category_colors, name = "Category") +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.12)) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.12)) +
  ggplot2::coord_equal(clip = "off") +
  ggplot2::labs(
    title = "PCM–PK interaction map",
    subtitle = "Synthetic example; gamma-absorbed posterior mean positions",
    x = "Aligned dimension 1",
    y = "Aligned dimension 2",
    caption = "Axes provide an arbitrary reporting orientation."
  ) +
  ggplot2::theme_classic(base_size = 9, base_family = "sans") +
  ggplot2::theme(
    axis.line = ggplot2::element_line(linewidth = 0.35, color = "black"),
    axis.ticks = ggplot2::element_line(linewidth = 0.35, color = "black"),
    legend.position = "right",
    legend.title = ggplot2::element_text(size = 8.5),
    legend.text = ggplot2::element_text(size = 8),
    plot.title = ggplot2::element_text(size = 11, face = "bold"),
    plot.subtitle = ggplot2::element_text(size = 8.5),
    plot.caption = ggplot2::element_text(size = 7.5, hjust = 0),
    plot.margin = ggplot2::margin(7, 16, 7, 7)
  )

if (requireNamespace("ggrepel", quietly = TRUE)) {
  plot_map <- plot_map + ggrepel::geom_text_repel(
    data = categories,
    ggplot2::aes(x = x_mean, y = y_mean, label = label),
    seed = 20260825L,
    size = 2.45,
    color = "black",
    box.padding = 0.30,
    point.padding = 0.18,
    min.segment.length = 0,
    segment.color = "grey65",
    segment.size = 0.25,
    max.overlaps = Inf,
    show.legend = FALSE
  )
  label_method <- "ggrepel"
} else {
  warning("Install ggrepel to reduce item-category label overlap.")
  plot_map <- plot_map + ggplot2::geom_text(
    data = categories,
    ggplot2::aes(x = x_mean, y = y_mean, label = label),
    size = 2.45,
    vjust = -0.85,
    check_overlap = TRUE,
    show.legend = FALSE
  )
  label_method <- "ggplot2 check_overlap"
}

output_dir <- file.path(archive_root, "results", "example", mode, "plots")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
pdf_file <- file.path(output_dir, "interaction_map.pdf")
width_mm <- 180
height_mm <- 150
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4

if (isTRUE(capabilities("cairo"))) {
  grDevices::cairo_pdf(pdf_file, width = width_in, height = height_in,
                       family = "sans", bg = "white")
} else {
  grDevices::pdf(pdf_file, width = width_in, height = height_in,
                 family = "sans", bg = "white")
}
print(plot_map)
invisible(grDevices::dev.off())

message("Interaction map written with ", label_method, ":")
message("  ", pdf_file)
