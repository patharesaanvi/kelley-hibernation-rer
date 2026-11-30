#!/bin/bash
#SBATCH --job-name=rer30_figures
#SBATCH --partition=128x24
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=rer30_figures_%j.out
#SBATCH --error=rer30_figures_%j.err

set -e
module load rerconverge/0.3.0
cd ~/kelley-hibernation-rer
Rscript scripts/plot_rer30_meeting.R
