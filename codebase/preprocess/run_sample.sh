#!/bin/bash
#SBATCH --ntasks=10
#SBATCH --time=04:00:00
#SBATCH --mem-per-cpu=5G
#SBATCH --output=logs/sample_%A_%a.out

cd $SCRATCH/l4_project
id=$(sed -n "${SLURM_ARRAY_TASK_ID}p" SRR_Acc_List.txt | tr -d '\r\n ')
[ -z "$id" ] && { echo "no id for task $SLURM_ARRAY_TASK_ID"; exit 1; }
echo "=== sample $id ==="

mkdir -p mapping_transcriptome/$id rsem/$id

if [ ! -s mapping_transcriptome/$id/Aligned.toTranscriptome.out.bam ]; then
  STAR --genomeDir genome/star-index \
       --runThreadN 10 \
       --readFilesIn rawdata/${id}.fastq.gz \
       --readFilesCommand zcat \
       --quantMode TranscriptomeSAM \
       --outSAMtype BAM SortedByCoordinate \
       --outFileNamePrefix mapping_transcriptome/$id/ || { echo "STAR FAILED $id"; exit 1; }
fi

if [ ! -s rsem/$id/$id.genes.results ]; then
  rsem-calculate-expression --alignments -p 10 -q \
       mapping_transcriptome/$id/Aligned.toTranscriptome.out.bam \
       genome/rsem_mm10_gencodeM25/rsem_mm10_gencodeM25 \
       rsem/$id/$id || { echo "RSEM FAILED $id"; exit 1; }
fi

echo "=== done $id ==="
