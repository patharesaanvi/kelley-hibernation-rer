# Mammalian Hibernation — Relative Evolutionary Rate Analysis

**Authors**. Saanvi Pathare, Avrami Aharonoff.

Kelley Lab computational research project investigating evolutionary-rate shifts associated with hibernation across mammals using RERconverge.

## Research objective

Identify genes with relatively accelerated or decelerated evolutionary rates associated with hibernation, including possible shared shifts across independently hibernating lineages. **The 30-gene pilot has exploratory phenotype-association results; no validated candidate hibernation genes have been established.**

> [!CAUTION]
> **Avrami's feedback.** A getting started section in the README would be useful. What modules did you have to load? What resources did you need and where can we find them? Or you can link to a getting started file you have somewhere else in this repo.

## Workflow

1. Start with the **Hiller 470-way mammalian alignment** and the selected mammalian assemblies.
> [!CAUTION]
> **Avrami's feedback.** What do you mean "Start with"? Does you mean to say "Download the alignment and corresponding genome assemblies?" If yes, please add "from...",.e.g, NCBI. If not, still needs clarification because I'm not sure what "Start with" means.
2. Identify human coding-exon intervals from MANE transcript annotations and extract corresponding aligned sequences.
> [!CAUTION]
> **Avrami's feedback.** Please add a link or reference to the MANE transcript so the reader knows what this is.  
3. Filter gene-specific alignments for missing sequence data and retained taxa.
> [!CAUTION]
> **Avrami's feedback.** I'm not sure what you mean by retained taxa. 
4. Use RAxML-NG to optimize branch lengths on a fixed species-tree topology.
5. Assemble compatible gene trees and import them using RERconverge `readTrees()`.
> [!CAUTION]
> **Avrami's feedback.** What does it mean to assemble compatible gene trees? Import them to where?
6. Calculate preliminary relative evolutionary-rate residuals with `getAllResiduals()`; inspect their structure and quality.
7. **Exploratory pilot completed (November 30):** construct binary hibernation paths, test 30 gene-level associations, generate three figures, and run an MSigDB pathway-enrichment technical test. Expand the gene background and validate phenotypes before biological conclusions.

## Upstream pilot progress — November 24, 2026

### Initial HBB pilot
- Prepared the selected-species metadata: **58 candidate mammals**, **53 represented in Hiller**.
- Extracted HBB coding-alignment data and fitted RAxML-NG branch lengths on a pruned, fixed Hiller topology.
- Confirmed that RERconverge `readTrees()` could import the single HBB tree; `getAllResiduals()` could not be completed meaningfully with this single-gene input.
- Performed HBB reference-gap, topology, bootstrap (100 replicates), and 10%-missingness checks; see the [November 17 notebook](notebooks/2026-11-17_quality_control.md).

> [!CAUTION]
> **Avrami's feedback.** Describe what the initial pilot in sentence structure before going into the hash marks of what you did. For example, "I ran a pilot on one gene in 50 species (30 non-hibernators, 20 hibernators) to confirm...". Please do the same with the Multi-gene technical pilot.

### Multi-gene technical pilot
- Adapted the existing extraction / RAxML-NG workflow for **30 selected protein-coding genes**.
- Staged **153 nonempty coding-exon files** from the Hiller 470-way alignment.
- Generated **30/30 gene-specific trees**, with **30–53 species per gene** after a **10% missing-data filter**. The script's minimum-species threshold was temporarily lowered from 35 to 4 after TRIM52 retained 30 species; this is a permissive **technical-test parameter, not an endorsed biological threshold**.
- Checked that all 30 fitted trees have compatible unrooted topologies on their respective overlapping species sets, with no missing, negative, or nonfinite fitted branch lengths. These checks do **not** establish alignment quality or orthology.
- Imported all 30 trees into RERconverge using `readTrees(minTreesAll = 3, max.read = 30)`. The resulting master tree includes **53 species**, with master branch lengths estimated from **three full-coverage genes**.
- Completed `getAllResiduals()`. The **preliminary** output is a **30 × 627 gene-by-phylogenetic-path residual matrix**. Column meaning, missing/undefined residuals, and the numerical suitability of the rates require further validation.
- At this historical stage, **no hibernation-phenotype association test had been run**; it was completed in the subsequent November 30 update.

See [November 24 lab notebook](notebooks/2026-11-24_pilot30.md) and [30-gene pilot workflow](docs/pilot30_workflow.md).

> [!CAUTION]
> **Avrami's feedback.** What do mean "At this historical stage"?

## Binary association, figures, and pathway-enrichment test

**Start here for this week's reproducible worked example:** [Binary association → visualizations → enrichment tutorial](docs/2026-11-30_binary_association_to_enrichment_tutorial.md).

Starting from previously calculated 30 × 627 RER residuals, the updated pilot assigned **31 hibernating and 22 non-hibernating species**, tested associations across **30 genes**, and generated three PDF figures. **TRIM52** had the smallest BH-adjusted gene-level p-value (**0.00233**); this remains a preliminary association under an unvalidated phenotype model.

The pathway test loaded **7,837 MSigDB C2 gene sets**. None overlapped at least 10 pilot genes. A relaxed **3-gene minimum** allowed **33 exploratory tests**; **none** had an adjusted p-value below 0.05. This completed the computational walkthrough as a technical pilot, **not** a biologically validated pathway analysis.

The tutorial contains the exact SLURM commands, script references, observed output snippets, output paths, and reproducibility limitations. The original PDFs and full output data are currently on Hummingbird, **not embedded in the GitHub documentation yet**.

> [!CAUTION]
> **Avrami's feedback.** Once again, please provide some context. How is this different from what you did earlier? I think you get straight into the work without setting the stage for the reader. 

## Next steps

- Understand the RERconverge path matrix and the missing/undefined residual values; determine whether further filtering or normalization checks are needed.
- Review coding alignment, strand/frame handling, orthology, and branch-length quality across genes.
- Decide a scientifically suitable minimum species/lineage coverage with the supervising researcher.
- The core Python staging/fitting scripts, five-/25-gene SLURM wrappers, RERconverge scripts and the three pilot candidate tables are committed. Five SLURM wrappers were updated to reference the repository's scripts/ directory; these revised wrappers have not been rerun on Hummingbird. The separate TRIM52-only candidate file and some exact run-preparation steps remain to document.
- Expand to a larger gene set before interpreting the preliminary gene-level and pathway results biologically.

## Repository structure

- [`config/`](config/) — Species metadata and configuration.
- [`scripts/`](scripts/) — Committed HBB and 30-gene Python/R scripts.
- [`slurm/`](slurm/) — SLURM submission wrappers for the 30-gene pilot, updated to invoke scripts in this repository.
- [`notebooks/`](notebooks/) — Dated research notes.
- [`docs/`](docs/) — Input requirements, HBB pilot, and 30-gene workflow documentation.
- [`results/`](results/) — Small, checked-in summaries (not large analysis outputs).

## Data storage

Large datasets, alignments, estimated trees, RERconverge RDS objects, and job output remain on Hummingbird under:

`/scratch/spathare/hibernation_rer/`

In particular, the combined pilot outputs are under `pilot30_combined/`. Core source code and candidate tables are committed. Full rerun still depends on original Hummingbird software modules, pre-staged UCSC exon data under scratch, and a fresh output directory; the separate TRIM52-only annotation file is not yet tracked. No rerun of the revised wrappers has been verified.

## Resources

- [Hiller 470-way Mammalian Alignment — UCSC](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons470way)
- [RERconverge — GitHub](https://github.com/nclark-lab/RERconverge)
> [!CAUTION]
> **Avrami's feedback.** This should be in the Getting Started section above.
