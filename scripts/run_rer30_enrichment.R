#!/usr/bin/env Rscript
# RERconverge pathway-enrichment technical test for the 30-gene hibernation pilot.
# Usage: Rscript scripts/run_rer30_enrichment.R /path/to/human_gene_symbols.gmt
# Input: updated binary_association.tsv; user-supplied, provenance-tracked GMT.
# Output: signed gene ranking, pathway coverage, results where testable.
# No claim of robust biological enrichment is justified for a 30-gene pilot.

suppressPackageStartupMessages(library(RERconverge))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript scripts/run_rer30_enrichment.R /path/to/human_gene_symbols.gmt")
}
gmt_file <- normalizePath(args[1], mustWork = TRUE)
root <- "/scratch/spathare/hibernation_rer"
infile <- file.path(root, "pilot30_binary_smoketest", "binary_association.tsv")
outdir <- file.path(root, "pilot30_enrichment_smoketest")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(infile))

res <- read.delim(infile, row.names = 1, check.names = FALSE)
stopifnot(nrow(res) == 30L, all(c("Rho", "P", "p.adj") %in% colnames(res)))
if (anyDuplicated(rownames(res))) stop("Duplicate gene identifiers in association table")

# getStat uses signed -log10(p) ranking; direction comes from Rho.
stats <- getStat(res)
if (!is.numeric(stats) || is.null(names(stats))) {
  stop("getStat did not return a named numeric gene-ranking vector")
}
ranked <- data.frame(gene = names(stats), signed_log10_p = as.numeric(stats))
ranked <- ranked[order(-ranked$signed_log10_p), , drop = FALSE]
write.table(ranked, file.path(outdir, "gene_ranking.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Genes in original association table:", nrow(res), "\n")
cat("Genes retained by getStat:", length(stats), "\n")

# GMT must have gene symbols matching association IDs (not Entrez IDs).
# Record file name and md5 so annotations can be traced to the source.
writeLines(c(paste("GMT file:", gmt_file),
             paste("GMT MD5:", unname(tools::md5sum(gmt_file))),
             paste("Analysis:", normalizePath(infile, mustWork = TRUE))),
           file.path(outdir, "input_provenance.txt"))
annots <- read.gmt(gmt_file)
# RERconverge::read.gmt returns a pathway-group object with
# $genesets and $geneset.names, NOT a bare named list of pathways.
if (!is.list(annots) || !all(c("genesets", "geneset.names") %in% names(annots))) {
  stop("read.gmt did not return the expected genesets/geneset.names structure")
}
genesets <- lapply(annots$genesets, unique)
path_names <- annots$geneset.names
if (length(genesets) == 0L || length(path_names) != length(genesets)) {
  stop("Invalid or empty GMT pathway collection")
}
overlap <- vapply(genesets, function(g) sum(g %in% names(stats)), integer(1))
counts <- data.frame(pathway = path_names,
                     genes_in_gmt_pathway = lengths(genesets),
                     pilot_genes_overlap = overlap)
counts <- counts[order(-counts$pilot_genes_overlap, counts$pathway), , drop = FALSE]
write.table(counts, file.path(outdir, "pathway_gene_overlap.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Pathways loaded:", length(genesets), "\n")
cat("Pathways with >= 10 pilot genes:", sum(overlap >= 10), "\n")
cat("Pathways with >= 3 pilot genes:", sum(overlap >= 3), "\n")
cat("Pilot genes matching any GMT pathway:",
    length(intersect(names(stats), unique(unlist(genesets, use.names = FALSE)))), "\n")

# The walkthrough requires the set of pathways nested under a named
# annotation collection and uses fastwilcoxGMTall(num.g=10).
annotlist <- list(MSigDB = annots)
if (sum(overlap >= 10) == 0L) {
  cat("No pathway reaches the walkthrough's default num.g=10.\n")
  cat("No enrichment test is possible at that cutoff for this gene set.\n")
  writeLines("No pathway overlaps with >= 10 pilot genes; no default-cutoff enrichment result.",
             file.path(outdir, "enrichment_default_status.txt"))
} else {
  enrichment <- fastwilcoxGMTall(stats, annotlist, outputGeneVals = TRUE, num.g = 10)
  saveRDS(enrichment, file.path(outdir, "enrichment_default_num10.rds"))
  capture.output(print(enrichment), file = file.path(outdir, "enrichment_default_num10.txt"))
  cat("Saved enrichment results using num.g=10.\n")
}

# Optional permissive smoke test: only for verifying function execution.
# With 30 selected genes, results from num.g=3 must NOT be interpreted
# as reliable biological pathway discoveries.
if (sum(overlap >= 3) > 0L) {
  cat("Running exploratory TECHNICAL-ONLY enrichment with num.g=3...\n")
  exploratory <- tryCatch(
    fastwilcoxGMTall(stats, annotlist, outputGeneVals = TRUE, num.g = 3),
    error = function(e) {
      message("Exploratory enrichment error: ", conditionMessage(e))
      NULL
    })
  if (!is.null(exploratory)) {
    saveRDS(exploratory, file.path(outdir, "enrichment_exploratory_num3.rds"))
    capture.output(print(exploratory),
                   file = file.path(outdir, "enrichment_exploratory_num3.txt"))
  }
} else {
  cat("No pathway has >= 3 overlapping genes; technical test skipped.\n")
}
cat("SUCCESS: enrichment input and coverage assessment completed in", outdir, "\n")
