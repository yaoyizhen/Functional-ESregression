#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ggplot2))

prediction_methods <- c("Oracle_NC", "Proposed_NC", "Oracle_L", "Proposed_L",
                        "FPCA_joint", "Multivariate_TS")
prediction_fields <- c("oracle_cap_pe", "pe_ordered", "pe_oracle", "pe_s",
                       "pe_joint", "pe_multivariate")
prediction_tails <- c(.2, .1, .05)

# Read and validate the complete prediction simulation CSV at path.
read_prediction_results <- function(path) {
  results <- read.csv(path)
  stopifnot(nrow(results) == 3600L, setequal(results$lambda, c(0, .5)),
            setequal(results$neff, c(100, 200, 400)),
            setequal(results$tau, prediction_tails),
            setequal(results$replicate, 1:200),
            all(table(results$lambda, results$neff, results$tau, results$replicate) == 1L),
            all(results$n_test == 200L),
            all(results$n_train == ceiling(results$neff / results$tau)),
            all(is.finite(as.matrix(results[prediction_fields]))),
            all(as.matrix(results[prediction_fields]) >= 0),
            all(results$oracle_cap_pe <= results$pe_oracle))
  adjusted <- as.matrix(results[c("n_oracle_adjusted", "n_proposed_adjusted")])
  stopifnot(all(adjusted >= 0 & adjusted <= results$n_test & adjusted == floor(adjusted)))
  results
}

# Draw prediction errors for neff = 200 using results from one lambda setting.
prediction_boxplot <- function(results) {
  middle <- results[results$neff == 200L, ]
  panels <- c("tau == 0.20", "tau == 0.10", "tau == 0.05")
  points <- do.call(rbind, lapply(seq_along(prediction_fields), function(i) {
    data.frame(tail = factor(middle$tau, levels = prediction_tails, labels = panels),
               method = factor(prediction_methods[i], levels = prediction_methods),
               error = middle[[prediction_fields[i]]])
  }))
  stopifnot(nrow(points) == 3600L, all(table(points$tail, points$method) == 200L))
  palette <- setNames(c("#0072B2", "#D55E00", "#56B4E9", "#E69F00", "#009E73", "#7B7B7B"),
                      prediction_methods)
  ggplot(points, aes(x = method, y = error, fill = method)) +
    geom_boxplot(linewidth = .68, width = .65, outlier.size = 1.65, outlier.colour = "grey36") +
    facet_grid(cols = vars(tail), labeller = label_parsed) +
    scale_fill_manual(values = palette, breaks = prediction_methods) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
    labs(x = NULL, y = "Squared ES prediction error", fill = NULL) +
    theme_grey(base_size = 11) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.position = "bottom", legend.key.size = grid::unit(11, "pt"),
          legend.key.spacing.x = grid::unit(6, "pt"),
          legend.text = element_text(size = 10), legend.margin = margin(3, 0, 0, 0),
          legend.box.spacing = grid::unit(0, "pt"), strip.text = element_text(size = 11),
          panel.spacing.x = grid::unit(7, "pt"), plot.margin = margin(5.5, 7, 7, 5.5))
}

# Write LaTeX rows to path using method labels and nine formatted values per row.
write_prediction_rows <- function(path, labels, values) {
  stopifnot(nrow(values) == length(labels), ncol(values) == 9L)
  lines <- vapply(seq_along(labels), function(i) {
    label <- gsub("_", "\\_", labels[i], fixed = TRUE)
    groups <- vapply(seq(1L, 7L, by = 3L), function(j) {
      paste(values[i, j:(j + 2L)], collapse = " & ")
    }, character(1))
    paste0("    & ", label, " & ", paste(groups, collapse = " && "), " \\\\")
  }, character(1))
  writeLines(lines, path)
}

# Read the prediction CSV at data_file and write summaries to table_dir and PDFs to figure_dir.
report_predictions <- function(data_file, table_dir, figure_dir) {
  all_results <- read_prediction_results(data_file)
  dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
  lo <- with(all_results, lambda == .5 & neff == 200L)
  num_adjusted <- sum(all_results$n_proposed_adjusted[lo])
  n_predictions <- sum(all_results$n_test[lo])
  message(sprintf("Figure 1 Proposed_NC adjustment: %.2f%% (%d/%d)",
                  100 * num_adjusted / n_predictions, num_adjusted, n_predictions))

  # Summarize one lambda setting, with mean_table, nc_table and figure_name as file stems.
  summarize_one <- function(lambda, mean_table, nc_table, figure_name) {
    results <- all_results[all_results$lambda == lambda, ]
    group <- results[c("neff", "tau")]
    averages <- aggregate(results[prediction_fields], group, mean)
    averages <- with(averages, averages[order(neff, -tau), ])
    counts <- aggregate(results[c("n_test", "n_oracle_adjusted", "n_proposed_adjusted")],
                        group, sum)
    counts <- with(counts, counts[order(neff, -tau), ])
    stopifnot(all(counts$n_test == 40000L))

    mean_matrix <- t(as.matrix(averages[prediction_fields]))
    percentages <- rbind(counts$n_oracle_adjusted, counts$n_proposed_adjusted)
    # Round exact halfway cases upward at two percentage decimals.
    half_up <- sweep(10000 * percentages, 2L, counts$n_test / 2, "+")
    rates <- sweep(half_up, 2L, counts$n_test, "%/%") / 100
    mean_display <- matrix(sprintf("%.4f", mean_matrix), nrow(mean_matrix))
    rate_display <- matrix(sprintf("%.2f", rates), nrow(rates))
    rate_tex <- matrix(paste0(rate_display, "\\%"), nrow(rates))
    write_prediction_rows(file.path(table_dir, paste0(mean_table, "_rows.tex")),
                          prediction_methods, mean_display)
    write_prediction_rows(file.path(table_dir, paste0(nc_table, "_rows.tex")),
                          prediction_methods[1:2], rate_tex)
    write.csv(averages, file.path(table_dir, paste0(mean_table, "_means.csv")), row.names = FALSE)
    write.csv(counts, file.path(table_dir, paste0(nc_table, "_counts.csv")), row.names = FALSE)
    figure <- prediction_boxplot(results)
    ggsave(file.path(figure_dir, paste0(figure_name, ".pdf")), plot = figure,
           width = 12, height = 3.99, device = cairo_pdf)

    headings <- sprintf("n = [%d/tau], tau = %s", averages$neff, averages$tau)
    # Combine method labels and formatted values with the simulation column headings.
    wide <- function(labels, values) {
      parts <- data.frame(Method = labels, values, check.names = FALSE)
      names(parts)[-1L] <- headings
      parts
    }
    list(means = wide(prediction_methods, mean_display),
         percentages = wide(prediction_methods[1:2], rate_display), figure = figure)
  }
  list(
    heterogeneous = summarize_one(.5, "table1", "table_s2", "fig_01_ES_prediction_error"),
    homoscedastic = summarize_one(0, "table_s1", "table_s3", "fig_S01_ES_prediction_error")
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Use report_predictions.R <prediction-results.csv> <output-dir>")
  invisible(report_predictions(args[1L], args[2L], args[2L]))
}
