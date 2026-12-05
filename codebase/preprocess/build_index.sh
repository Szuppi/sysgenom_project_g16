#!/bin/bash
#SBATCH --ntasks=10
#SBATCH --time=04:00:00
#SBATCH --mem-per-cpu=5G
#SBATCH --output=logs/build_index_%j.out

cd $SCRATCH/l4_project
mkdir -p genome/star-index genome/rsem_mm10_gencodeM25

STAR --runThreadN 10 --runMode genomeGenerate \
     --genomeDir genome/star-index \
     --genomeFastaFiles genome/GRCm38.primary_assembly.genome.fa \
     --sjdbGTFfile genome/gencode.vM25.annotation.gtf \
     --sjdbOverhang 73

rsem-prepare-reference --gtf genome/gencode.vM25.annotation.gtf \
     genome/GRCm38.primary_assembly.genome.fa \
     genome/rsem_mm10_gencodeM25/rsem_mm10_gencodeM25
