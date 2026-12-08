#!/usr/bin/env bash
# 00_download_data.sh: download the two GEO supplementary files used in this project.
# Run from the project root:  bash scripts/00_download_data.sh
set -euo pipefail
mkdir -p data
BASE="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE124nnn/GSE124410/suppl"
curl -L -o data/GSE124410_raw_counts.csv.gz  "$BASE/GSE124410_raw_counts.csv.gz"
curl -L -o data/GSE124410_sample_info.csv.gz "$BASE/GSE124410_sample_info.csv.gz"
ls -lh data
