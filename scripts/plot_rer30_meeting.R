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
  plot.phylo(trees$masterTree, type = "phylogram", use.edge.length = FALSE,
             direction = "rightwards", cex = 0.68, tip.color = tip_col,
             no.margin = FALSE, label.offset = 0.4,
             main = "Hibernation phenotype: 53 mammalian species")
  legend("topleft",
         legend = c(paste0("Foreground / hibernation (", sum(fg), ")"),
                    paste0("Background / non-hibernation (", sum(bg), ")")),
         text.col = c("#C44E52", "#4477AA"), bty = "n", cex = 0.85)
}, finally = dev.off())
cat("Created:", tree_file, "\n")

# 2. TRIM52 RER phylogenetic heatmap using the walkthrough's treePlotRers.
# This plot shows the gene's relative rates; it does not, by itself,
# color the foreground/background phenotype.
rer_file <- file.path(outdir, "02_TRIM52_RER_phylogeny.pdf")
stopifnot("TRIM52" %in% rownames(rermat),
          "TRIM52" %in% names(trees$trees))
pdf(rer_file, width = 14, height = 16, useDingbats = FALSE)
tryCatch({
  treePlotRers(treesObj = trees, rermat = rermat,
               index = "TRIM52", type = "c", nlevels = 9, figwid = 14)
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
  par(mar = c(5, 9, 4, 3))
  plot(x, y, type = "n", ylim = c(0.5, n + 0.5), xlim = lim,
       yaxt = "n", ylab = "", xlab = "RER–hibernation association (Rho)",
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
  mtext("Exploratory 30-gene pilot; not validated biological evidence",
        side = 1, line = 3.2, cex = 0.77, col = "gray40")
}, finally = dev.off())
cat("Created:", rank_file, "\n")
cat("SUCCESS: Three pilot figures generated in", outdir, "\n")
