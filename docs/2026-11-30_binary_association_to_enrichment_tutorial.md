# Hibernation association and enrichment tutorial

> [!CAUTION]
> **Avrami's feedback.** Instead of starting with what where this tutorial fits in the context of your notebook, start fresh. Write this as an independent piece. Just begin with what this tutorial will do. For example, "This tutorial includes the steps to run RERConverge on Hummingbird on a random set of 30 genes. In this tutorial, I show how to load gene trees with readTrees, estimate RER with getAllResiduals, and run a binary trait analysis using hibernation as a binary trait."

This **example** documents what I ran **after** the 30-gene gene trees and relative evolutionary-rate (RER) residuals were generated. Earlier steps (sequence retrieval, alignment, RAxML-NG, `readTrees`, `getAllResiduals`) will receive their own tutorial later.

**Purpose:** reproduce the binary-trait association, three figures, and pathway-enrichment technical test on UCSC Hummingbird. Results are **exploratory**: the phenotype labels, phylogenetic treatment, gene coverage and RER estimates require biological validation. The documented commands ran on existing Hummingbird inputs.

## 0. What you need before starting

> [!CAUTION]
> **Avrami's feedback.**  What does "Repository checkout" mean? I've never heard of this term. Try to use the simplest terms possible or give an explanation.

- Repository checkout: `~/kelley-hibernation-rer`
- Hummingbird software module: `rerconverge/0.3.0` (the SLURM scripts load this)
- Precomputed input files on Hummingbird:
  - `/scratch/spathare/hibernation_rer/pilot30_combined/rer30_trees.rds` (30 imported gene trees and 53-species master tree)
  - `/scratch/spathare/hibernation_rer/pilot30_combined/rer30_residuals.rds` (30 × 627 RER matrix)
> [!CAUTION]
> **Avrami's feedback.** The precomputed input files are not so useful because the reader may not have access to your folders. This tutorial should be an independent document, which means it should include how to make or download the input files or, ff there are not big files, you can store them on this GitHub repo and link them in the tutorial along with a link on how you generated them. 
- Phenotype assignments in [`config/species_metadata.tsv`](../config/species_metadata.tsv). Classifications refer to the **53 species represented in the master tree**, not every row of this file.
- For the enrichment section: **human gene symbols** GMT `c2.all.v2026.2.Hs.symbols.gmt` from [MSigDB C2 Curated Gene Sets](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp). The Entrez-ID version is not interchangeable with our gene-symbol IDs.
> [!CAUTION]
> **Avrami's feedback.** Explain what you mean by human gene symbols.
> [!CAUTION]
> **Avrami's feedback.** Might be useful to link the RERConverge walkthrough, https://github.com/nclark-lab/RERconverge/blob/master/vignettes/FullWalkthroughUTD.pdf, for the Getting Started.

The scripts currently use absolute `/scratch/spathare/hibernation_rer/` paths and write into existing named output directories. Change these paths for another user/system, and **save previous results before rerunning** because outputs may be overwritten. The GMT file, upstream .rds objects, raw sequence inputs, and original PDF outputs are not stored in this repository.

### Update code on Hummingbird

```bash
cd ~/kelley-hibernation-rer
module load git/2.52.0
git pull --ff-only origin main
```

> [!CAUTION]
> **Avrami's feedback.** What does this mean? I think I get what you mean, but imagine someone else is trying to reproduce this. Why would they need to do this when you never had them clone your repo to begin with? Should there be something in the Getting Started about cloning the repo?

If `git: command not found` appears, loading the Git module as shown above fixes that shell environment.

## 1. Assign the binary hibernation phenotype and test associations

The [binary analysis script](../scripts/run_rer30_binary.R) reads the stored trees, stored RER matrix, and metadata. For the **updated** pilot, 31 species are classified as foreground (hibernation), 22 as background (non-hibernation), and none is left conditional/excluded. 

**How it works — actual code excerpt:**

```r
trees <- readRDS(file.path(root, "rer30_trees.rds"))
rer <- readRDS(file.path(root, "rer30_residuals.rds"))
metadata <- read.delim("config/species_metadata.tsv", stringsAsFactors = FALSE)

# The full script matches metadata assembly_id to master-tree tip labels.
trait_tree <- trees$masterTree
trait_tree$edge.length <- rep(0, nrow(trait_tree$edge))
terminal_row <- match(seq_along(trees$masterTree$tip.label),
                      trait_tree$edge[, 2])
trait_tree$edge.length[terminal_row[foreground]] <- 1

phenv <- tree2Paths(trait_tree, trees)
association <- correlateWithBinaryPhenotype(
  rer, phenv, min.sp = 10, min.pos = 2, weighted = "auto"
)
```

> [!CAUTION]
> **Avrami's feedback.** You wrote "How it works" but didn't explain how it works. You just gave an exerpt of the script. Explain how it works. What are the inputs of this script? Dependencies? It seems like I can just put this script on hpc along with the precomputed input files and the phenotype assignments, and it'll run. Is this true? Is there a directory structure that needs to be followed? Does it matter where I store all the input files. Perhaps you should add what parts (i.e., paths) in the script need to be changed on someone else's hpc before running.

**Important:** this excerpt shows the key operations; `foreground`, `root`, and input validation are defined in the full [script](../scripts/run_rer30_binary.R). Only **terminal branches** are coded foreground (1); internal branches are coded 0. I did **not** reconstruct ancestral hibernation states. The RER matrix and phenotype vector each have 627 path positions; these are not 627 distinct species or independent experiments.

**Run the actual script using SLURM:**

```bash
cd ~/kelley-hibernation-rer
sbatch slurm/run_rer30_binary.sh
```

Updated association run: **SLURM job 1038439**. Expected outputs under `/scratch/spathare/hibernation_rer/pilot30_binary_smoketest/`:

> [!CAUTION]
> **Avrami's feedback.** this slurm output should be stored on this repo. User may not have access to your scratch, also things get deleted in scratch.

| File | What it contains |
| --- | --- |
| `phenotype_species.tsv` | Matched master-tree species, names, and classifications |
| `hibernation_paths.rds` | Binary trait mapped to phylogenetic paths |
| `binary_association.tsv` | Gene-level `Rho`, `N`, `P`, and `p.adj` |
| `binary_association.rds` | Same association results in R form |

**Original output files (publish from Hummingbird):**

- [`phenotype_species.tsv` — all 53 species and foreground/background classifications](../results/pilot30_binary/phenotype_species.tsv)
- [`binary_association.tsv` — the original 30-gene Rho, N, P, and p.adj table](../results/pilot30_binary/binary_association.tsv)

**Observed output from the binary association analysis (SLURM job 1038439):**

```text
Foreground: 31  Background: 22  Conditional excluded: 0
Phenotype path entries: 627
Residual matrix dimensions: 30 x 627
Association table dimensions: 30 x 4
```

The following gene statistics were copied from the actual updated association output, not generated for illustration:

| Gene | Rho | N | P | BH-adjusted P |
| --- | ---: | ---: | ---: | ---: |
| TRIM52 | +0.480716 | 47 | 0.0000777224 | 0.00233167 |
| MTFR2 | −0.272471 | 78 | 0.00362338 | 0.0543507 |
| CMA1 | +0.207857 | 88 | 0.0186061 | 0.186061 |
| IRX1 | −0.220118 | 61 | 0.0383299 | 0.287474 |

`P` is the raw association p-value; `p.adj` applies Benjamini–Hochberg correction across the 30 pilot genes. At a **chosen FDR threshold of 0.05**, only TRIM52 passes. The threshold is a conventional interpretation rule, **not** an argument passed to `correlateWithBinaryPhenotype()`. No biological causality is established.

## 2. Generate the three figures

> [!CAUTION]
> **Avrami's feedback.** "the tree figures" is too vague. Need to start writing in more specific language.

**Question:** What species were assigned to each group, how do TRIM52 rates vary across branches, and how do all 30 genes rank by association?

The [plotting script](../scripts/plot_rer30_figures.R) reads the **already calculated** trees, RERs, phenotype classification and association table. It does **not** refit gene trees or rerun associations.

```bash
cd ~/kelley-hibernation-rer
sbatch slurm/run_rer30_figures.sh
```

**Observed output filenames** in `/scratch/spathare/hibernation_rer/pilot30_meeting_figures/`:

| Figure | Source/function | How to read it |
| --- | --- | --- |
| `01_foreground_background_phylogeny.pdf` | 53-species master phylogeny; metadata-matched common names | Red labels = 31 hibernators; blue = 22 non-hibernators |
| `02_TRIM52_RER_phylogeny.pdf` | `returnRersAsTree(trees, rermat, "TRIM52", plot = FALSE)` | TRIM52 branch RERs: red positive, blue negative, white near zero, gray missing; 30 retained species |
| `03_all30_gene_associations.pdf` | Association table `Rho` column | All 30 correlation coefficients; TRIM52 highlighted, not the only tested gene |

For the TRIM52 tree, I used branch colors to represent relative evolutionary rates instead of using the RER values as branch lengths. I also replaced the genome assembly IDs with common species names to make the figure easier to read. These changes only affect how the tree is displayed, not the underlying results.

**Generated figures**

The plotting script above writes three PDF figures to `/scratch/spathare/hibernation_rer/pilot30_meeting_figures/`. The original PDFs are linked below so the results can be inspected without repeating the analysis.

**Figure 1 — Foreground/background assignments**

[View Figure 1: 53-species phenotype phylogeny (PDF)](assets/2026-11-30/01_foreground_background_phylogeny.pdf)

Red species labels represent the 31 species classified as hibernating; blue labels represent the 22 non-hibernating species.

**Figure 2 — TRIM52 relative evolutionary rates**

[View Figure 2: TRIM52 RER phylogeny (PDF)](assets/2026-11-30/02_TRIM52_RER_phylogeny.pdf)

Branch color represents RER values (red = positive, blue = negative, white = near zero, gray = unavailable) for the 30 species retained in TRIM52. Branch lengths in this display do not represent physical evolutionary distances.

**Figure 3 — Gene associations with hibernation**

[View Figure 3: All 30 gene associations (PDF)](assets/2026-11-30/03_all30_gene_associations.pdf)

The figure plots the `Rho` association coefficient for all 30 genes, highlighting TRIM52. The actual association statistics are available in [`binary_association.tsv`](../results/pilot30_binary/binary_association.tsv).

## 3. Run the MSigDB pathway-enrichment technical test

**Inputs:** `binary_association.tsv` from step 1 and MSigDB `c2.all.v2026.2.Hs.symbols.gmt` (7,837 C2 curated gene sets). The exact GMT filename/version must be recorded; I recorded the MSigDB file version and saved a checksum in input_provenance.txt to verify which pathway annotation file was used.

The [analysis script](../scripts/run_rer30_enrichment.R) executes these operations:

```r
stats <- getStat(res)
annots <- read.gmt(gmt_file)
annotlist <- list(MSigDB = annots)
# Only if at least 10 genes overlap a pathway:
fastwilcoxGMTall(stats, annotlist, outputGeneVals = TRUE, num.g = 10)
# Technical-only fallback, if at least 3 genes overlap a pathway:
fastwilcoxGMTall(stats, annotlist, outputGeneVals = TRUE, num.g = 3)
```

The production script checks overlap counts before invoking each test. The code block above is the call sequence, **not** a single executable replacement for the linked script.

**Transfer GMT to Hummingbird from a separate Mac Terminal:**

```bash
scp ~/Downloads/c2.all.v2026.2.Hs.symbols.gmt spathare@hb.ucsc.edu:~/
```

**Submit the same command used for the successful run (SLURM job 1038515):**

```bash
cd ~/kelley-hibernation-rer
sbatch slurm/run_rer30_enrichment.sh "$HOME/c2.all.v2026.2.Hs.symbols.gmt"
```

**Actual captured job output:**

```text
Pathways loaded: 7837
Pathways with >= 10 pilot genes: 0
Pathways with >= 3 pilot genes: 33
Pilot genes matching any GMT pathway: 29
No pathway reaches the walkthrough's default num.g=10.
No enrichment test is possible at that cutoff for this gene set.
Running exploratory TECHNICAL-ONLY enrichment with num.g=3...
SUCCESS: enrichment input and coverage assessment completed in /scratch/spathare/hibernation_rer/pilot30_enrichment_smoketest
```

The stderr file reported `Read 7837 records`, `Read 608815 items`, and `33 results for annotation set MSigDB`. R's `LC_*` locale warnings were nonfatal for this run.

**Inspect the results:**

```bash
ROOT=/scratch/spathare/hibernation_rer/pilot30_enrichment_smoketest
cat "$ROOT/enrichment_default_status.txt"
head -n 8 "$ROOT/gene_ranking.tsv"
head -n 8 "$ROOT/pathway_gene_overlap.tsv"
cat "$ROOT/enrichment_exploratory_num3.txt"
```

**Actual selected exploratory results:**

| MSigDB gene set | Stat | Raw p | Adjusted p | Pilot genes in set |
| --- | ---: | ---: | ---: | ---: |
| `MEISSNER_BRAIN_HCP_WITH_H3K4ME3_AND_H3K27ME3` | −0.5000 | 0.005225 | 0.172413 | 3 |
| `NUYTTEN_EZH2_TARGETS_DN` | −0.4103 | 0.021931 | 0.361855 | 3 |
| `GRAESSMANN_APOPTOSIS_BY_DOXORUBICIN_UP` | −0.2667 | 0.064672 | 0.633336 | 5 |
| `PEREZ_TP53_TARGETS` | +0.1900 | 0.229493 | 0.797761 | 4 |

**Interpretation:** No pathway reached the **walkthrough's minimum 10-gene overlap**, so the default enrichment was not run. At a **relaxed minimum of 3** (for testing pipeline execution), 33 gene sets were evaluated; two had raw p < 0.05, **zero had adjusted p < 0.05**. The negative enrichment statistics refer to low ranks in the signed association list, **not** measured downregulation during hibernation.

[View selected pathway-enrichment results (CSV)](../results/2026-11-30_enrichment_selected_output.csv). This file contains seven representative pathways from the 33 tested; the full exploratory output remains on Hummingbird.

## 4. Check completed run and caveats

On Hummingbird:

```bash
sacct -j 1038439,1038515 --format=JobID,JobName,State,ExitCode,Elapsed
ls -lh /scratch/spathare/hibernation_rer/pilot30_binary_smoketest/
ls -lh /scratch/spathare/hibernation_rer/pilot30_meeting_figures/
ls -lh /scratch/spathare/hibernation_rer/pilot30_enrichment_smoketest/
```

To verify the enrichment results from job 1038515, inspect `rer30_enrich_1038515.out` and `rer30_enrich_1038515.err` from the submission directory, along with the saved result file. These are **historical job IDs**, not commands that re-create the outputs.

### Limits of what is reproducible today

1. We have executable scripts for this week's stages, but we **cannot yet reproduce the entire project from an empty checkout**: precomputed RER objects and the GMT download are external.
2. The foreground assignment is preliminary; ancestral branches are all coded background. More defensible ancestral-state modeling may change associations.
3. The 30-gene pilot includes uneven species coverage and missing RER residuals; the master reference lengths rely on three full-coverage genes.
4. RERconverge previously emitted a warning about differences between phenotype species and those used for RER calculation; investigate before biological interpretation.
5. With a small, selected pilot gene list, the exploratory three-gene-overlap enrichment test is **not evidence of a hibernation pathway**.

**Outcome:** This week's scripts completed a technical end-to-end demonstration from previously computed RER residuals through phenotype association, visualization, and pathway-overlap/enrichment assessment. One pilot gene (TRIM52) met the chosen gene-level FDR threshold; no curated pathway met the exploratory pathway-level FDR threshold.

## Sources and related work

- [Full binary-phenotype script](../scripts/run_rer30_binary.R) and [SLURM wrapper](../slurm/run_rer30_binary.sh)
- [Figure script](../scripts/plot_rer30_figures.R) and [SLURM wrapper](../slurm/run_rer30_figures.sh)
- [Enrichment script](../scripts/run_rer30_enrichment.R) and [SLURM wrapper](../slurm/run_rer30_enrichment.sh)
- [November 24 upstream pilot notebook](../notebooks/2026-11-24_pilot30.md) (upstream work, not repeated here)
- [RERconverge source](https://github.com/nclark-lab/RERconverge)
- [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp)
