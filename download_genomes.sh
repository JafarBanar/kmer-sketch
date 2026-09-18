#!/usr/bin/env bash
# Download the 14 reference genomes listed in genomes.tsv from NCBI RefSeq (about 70 MB).
set -euo pipefail
mkdir -p genomes
tail -n +2 genomes.tsv | while IFS=$'\t' read -r acc label genus; do
  [ -s "genomes/$acc.fasta" ] && continue
  curl -s -f "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$acc&rettype=fasta&retmode=text" -o "genomes/$acc.fasta"
  echo "$acc  $label"
  sleep 0.5
done
