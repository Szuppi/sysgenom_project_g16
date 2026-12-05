#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --time=04:00:00
#SBATCH --mem-per-cpu=2G
#SBATCH --output=logs/dl_%x_%j.out

module load eth_proxy

ID=$(echo "$1" | tr -d '\r\n ')
if [ -z "$ID" ]; then
    echo "Error: Pass an SRR ID"
    exit 1
fi

cd $SCRATCH/l4_project/rawdata || exit 1

echo "=== Fetching FASTQ links from ENA for $ID ==="
URLS=""
for i in {1..10}; do
    URLS=$(curl -sf --connect-timeout 60 \
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${ID}&result=read_run&fields=fastq_ftp&format=tsv" \
        | tail -n +2 | cut -f2 | tr ';' '\n' | sed '/^$/d')
    [ -n "$URLS" ] && break
    echo "Waiting for ENA API (attempt $i)..."
    sleep 10
done

if [ -z "$URLS" ]; then
    echo "FAILED to get ENA URLs for $ID"
    exit 1
fi

for u in $URLS; do
    FNAME=$(basename "$u")
    echo "=== Downloading $FNAME ==="
    until curl -fL -C - --connect-timeout 120 --max-time 1800 -o "$FNAME" "https://${u}"; do
        echo "Proxy paused $FNAME, resuming in 15s..."
        sleep 15
    done
done

echo "=== Verifying gzip integrity for $ID ==="
gzip -t "${ID}"*.fastq.gz || { echo "CORRUPT GZIP for $ID"; exit 1; }

echo "=== FINISHED $ID ==="
ls -lh "${ID}"*.fastq.gz
