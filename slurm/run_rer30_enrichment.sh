#!/bin/bash
#SBATCH --job-name=rer30_enrich
#SBATCH --partition=128x24
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=rer30_enrich_%j.out
#SBATCH --error=rer30_enrich_%j.err

# Pass the absolute path of a downloaded human gene-symbol GMT as argument.
set -e
if [ "$#" -ne 1 ]; then
  echo "Usage: sbatch slurm/run_rer30_enrichment.sh /path/to/human_gene_symbols.gmt" >&2
  exit 2
fi
module load rerconverge/0.3.0
cd ~/kelley-hibernation-rer
Rscript scripts/run_rer30_enrichment.R "$1"
