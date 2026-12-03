#!/bin/bash

set -euo pipefail

mkdir -p data/processed

BASE_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153873/suppl"

/usr/bin/curl -fL "$BASE_URL/GSE153873_summary_count.star.txt.gz" -o data/processed/GSE153873_counts.txt.gz

/usr/bin/curl -fL "$BASE_URL/GSE153873_summary_count.ercc.txt.gz" -o data/processed/GSE153873_ercc.txt.gz
