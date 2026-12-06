#!/bin/bash
# Build data/preprocessed/L4_gene_annotation.csv (gene_id, gene_name) from the
# GENCODE M25 annotation used to build the STAR/RSEM index. Run from the repo root.
set -euo pipefail

url=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz
out=data/preprocessed/L4_gene_annotation.csv
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

curl -fsSL "$url" -o "$tmp/annotation.gtf.gz"
{
  echo '"gene_id","gene_name"'
  zcat "$tmp/annotation.gtf.gz" | awk -F'\t' '$3 == "gene" {
    match($9, /gene_id "[^"]+"/);   id   = substr($9, RSTART + 9,  RLENGTH - 10)
    match($9, /gene_name "[^"]+"/); name = substr($9, RSTART + 11, RLENGTH - 12)
    printf "\"%s\",\"%s\"\n", id, name
  }'
} > "$out"
