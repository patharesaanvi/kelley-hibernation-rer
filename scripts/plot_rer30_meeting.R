#!/usr/bin/env Rscript
# Three meeting-ready figures for the UPDATED 30-gene hibernation pilot.
# Reads existing RERconverge results; does NOT repeat tree fitting or association tests.
# Execute from the repository root after the updated binary association job has completed.
suppressPackageStartupMessages(library(RERconverge))
suppressPackageStartupMessages(library(ape))

root <- "/scratch/spathare/hibernation_rer"
outdir <- file.path(root, "pilot30_meeting_figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
trees <- readRDS(file.path(root, "pilot30_combined", "rer30_trees.rds"))
rermat <- readRDS(file.path(root, "pilot30_combined", "rer30_residuals.rds"))
result_file <- file.path(root, "pilot30_binary_smoketest", "binary_association.tsv")
stopifnot(file.exists(result_file))
results <- read.delim(result_file, row.names = 1, check.names = FALSE,
                      stringsAsFactors = FALSE)
required <- c("Rho", "N", "P", "p.adj")
stopifnot(all(required %in% names(results)))
stopifnot(nrow(results) == 30L, "TRIM52" %in% rownames(results))
results <- results[order(results$Rho), , drop = FALSE]

# Load classification recorded BY the completed binary-analysis job,
# avoiding any mismatch with edits to metadata made after that job.
class_file <- file.path(root, "pilot30_binary_smoketest", "phenotype_species.tsv")
stopifnot(file.exists(class_file))
class <- read.delim(class_file, stringsAsFactors = FALSE)
stopifnot(all(c("assembly_id", "common_name", "phenotype") %in% names(class)))
tips <- trees$masterTree$tip.label
idx <- match(tips, class$assembly_id)
if (anyNA(idx)) stop("Classification missing master-tree species: ",
                     paste(tips[is.na(idx)], collapse = ", "))
class <- class[idx, , drop = FALSE]
fg <- class$phenotype == "foreground"
bg <- class$phenotype == "background"
excluded <- class$phenotype == "excluded_conditional"
if (any(!(fg | bg | excluded))) stop("Unrecognized classification values")
cat("Foreground:", sum(fg), "Background:", sum(bg),
    "Excluded:", sum(excluded), "\n")
if (sum(fg) != 31L || sum(bg) != 22L || sum(excluded) != 0L)
  stop("Expected UPDATED 31/22/0 classification. Confirm latest binary job completed.")

# 1. Species phylogeny colored by the updated classification.
tree_file <- file.path(outdir, "01_foreground_background_phylogeny.pdf")
pdf(tree_file, width = 13, height = 17, useDingbats = FALSE)
tryCatch({
  tip_col <- ifelse(fg, "#C44E52", ifelse(bg, "#4477AA", "#888888"))
  par(mar = c(2, 1, 4, 2))
  # Replace assembly IDs with common species names for display only.
  # Do not modify the original master-tree labels used by RERconverge.
  display_tree <- trees$masterTree
  display_names <- trimws(class$common_name)
  if (anyNA(display_names) || any(!nzchar(display_names)) ||
      anyDuplicated(display_names)) {
    stop("Common species names must be nonempty and unique for plotting")
  }
  display_tree$tip.label <- display_names
  plot.phylo(display_tree, type = "phylogram", use.edge.length = FALSE,
             direction = "rightwards", cex = 0.68, tip.color = tip_col,
             no.margin = FALSE, label.offset = 0.4,
             main = "Hibernation phenotype: 53 mammalian species")
  legend("topleft",
         legend = c(paste0("Foreground / hibernation (", sum(fg), ")"),
                    paste0("Background / non-hibernation (", sum(bg), ")")),
         text.col = c("#C44E52", "#4477AA"), bty = "n", cex = 0.85)
}, finally = dev.off())
cat("Created:", tree_file, "\n")

# 2. TRIM52 RER phylogeny. The prior treePlotRers PDF clipped almost
# the entire tree; instead extract RERs as a phylo object and plot with ape.
# The returned tree carries RER values as edge lengths (not elapsed time).
rer_file <- file.path(outdir, "02_TRIM52_RER_phylogeny.pdf")
stopifnot("TRIM52" %in% rownames(rermat),
          "TRIM52" %in% names(trees$trees))
trim_rer_tree <- returnRersAsTree(trees, rermat, "TRIM52", plot = FALSE)
stopifnot(inherits(trim_rer_tree, "phylo"),
          length(trim_rer_tree$edge.length) == nrow(trim_rer_tree$edge))

# Change tip labels for display only: map TRIM52 assembly IDs to the
# common names recorded in the same phenotype metadata as Figure 1.
# The phylogeny and RER branch values are left unchanged.
trim_idx <- match(trim_rer_tree$tip.label, class$assembly_id)
if (anyNA(trim_idx)) {
  stop("No common name for TRIM52 tips: ",
       paste(trim_rer_tree$tip.label[is.na(trim_idx)], collapse = ", "))
}
trim_names <- trimws(class$common_name[trim_idx])
if (anyNA(trim_names) || any(!nzchar(trim_names)) ||
    anyDuplicated(trim_names)) {
  stop("TRIM52 common species names must be nonempty and unique")
}
trim_rer_tree$tip.label <- trim_names
rates <- trim_rer_tree$edge.length
finite <- is.finite(rates)
if (!any(finite)) stop("TRIM52 contains no finite branch RER values")
max_abs <- max(abs(rates[finite]))
if (max_abs <= 0) max_abs <- 1
# Blue = negative RER; white = zero; red = positive RER; grey = NA.
palette_rer <- grDevices::colorRampPalette(c("#2166AC", "#FFFFFF", "#B2182B"))(101)
rate_indices <- 1 + round(100 * (pmax(-max_abs, pmin(max_abs, rates)) + max_abs) /
                            (2 * max_abs))
edge_cols <- rep("#AAAAAA", length(rates))
edge_cols[finite] <- palette_rer[rate_indices[finite]]
pdf(rer_file, width = 15, height = 17, useDingbats = FALSE)
tryCatch({
  layout(matrix(c(1, 2), nrow = 1), widths = c(8, 2))
  par(mar = c(2, 1, 4, 1))
  plot.phylo(trim_rer_tree, use.edge.length = FALSE, type = "phylogram",
             direction = "rightwards", edge.color = edge_cols,
             edge.width = 2.6, cex = 0.72, no.margin = FALSE,
             main = "TRIM52: relative evolutionary rates across mammals")
  par(mar = c(5, 1, 6, 4))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(-1.1, 1.1))
  breaks <- seq(-max_abs, max_abs, length.out = 102)
  for (i in seq_len(101))
    rect(0.12, breaks[i] / max_abs, 0.52, breaks[i+1] / max_abs,
         col = palette_rer[i], border = NA)
  axis(4, at = seq(-1, 1, length.out = 5),
       labels = sprintf("%.2f", seq(-max_abs, max_abs, length.out = 5)),
       las = 1, tick = FALSE, cex.axis = 0.9)
  text(0.32, 1.09, "RER", cex = 1.1, font = 2)
  text(0.32, -1.09, "Gray: missing RER", cex = 0.75)
}, finally = dev.off())
cat("Created:", rer_file, "\n")

# 3. Horizontal ranking of ALL 30 association coefficients.
# Highlight TRIM52 and mark the FDR 0.05 threshold in legend.
rank_file <- file.path(outdir, "03_all30_gene_associations.pdf")
pdf(rank_file, width = 12, height = 11, useDingbats = FALSE)
tryCatch({
  n <- nrow(results)
  y <- seq_len(n)
  cols <- ifelse(rownames(results) == "TRIM52", "#C44E52", "#4477AA")
  x <- as.numeric(results$Rho)
  lim <- range(c(-0.35, 0.55, x), finite = TRUE)
  par(mar = c(7, 9, 4, 3))
  plot(x, y, type = "n", ylim = c(0.5, n + 0.5), xlim = lim,
       yaxt = "n", ylab = "", xlab = "Correlation with hibernation (Rho)",
       main = "30-gene pilot: association with hibernation")
  abline(v = 0, col = "gray70", lty = 2)
  segments(0, y, x, y, col = cols, lwd = 2)
  points(x, y, pch = 19, col = cols, cex = 1.25)
  axis(2, at = y, labels = rownames(results), las = 2, tick = FALSE,
       cex.axis = 0.83)
  legend("topleft",
         legend = c(sprintf("TRIM52: Rho = %.3f, FDR = %.4g",
                            results["TRIM52", "Rho"],
                            results["TRIM52", "p.adj"]),
                    "Other pilot genes"),
         pch = 19, col = c("#C44E52", "#4477AA"), bty = "n",
         cex = 0.84)
  mtext("Exploratory pilot; biological interpretation requires validation",
        side = 1, line = 5.1, cex = 0.73, col = "gray40")
}, finally = dev.off())
cat("Created:", rank_file, "\n")
cat("SUCCESS: Three pilot figures generated in", outdir, "\n")
