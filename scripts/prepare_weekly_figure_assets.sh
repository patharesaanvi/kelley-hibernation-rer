#!/bin/bash
# Publish the three ORIGINAL PDFs already saved by RERconverge on Hummingbird.
# This does not regenerate or alter any scientific results.
# Run from the repository root ON Hummingbird, then inspect and push the commit.
set -euo pipefail
cd ~/kelley-hibernation-rer
src=/scratch/spathare/hibernation_rer/pilot30_meeting_figures
dest=docs/assets/2026-11-30
mkdir -p "$dest"
for stem in 01_foreground_background_phylogeny 02_TRIM52_RER_phylogeny 03_all30_gene_associations; do
    test -s "$src/$stem.pdf" || { echo "Missing: $src/$stem.pdf" >&2; exit 1; }
    cp "$src/$stem.pdf" "$dest/$stem.pdf"
    if command -v pdftoppm >/dev/null 2>&1; then
        pdftoppm -f 1 -singlefile -r 110 -png "$dest/$stem.pdf" "$dest/$stem"
    else
        echo "pdftoppm missing; PDF copied. To embed a PNG, convert on your Mac and upload manually: $stem" >&2
    fi
done
echo "Figure files prepared in $dest"
git status --short "$dest"
echo "Review files and publish with:"
echo "  git add $dest"
echo '  git commit -m "Add original weekly analysis figures"'
echo "  git push origin main"
