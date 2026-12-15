#!/bin/bash

set -Eeuo pipefail

trap 'status=$?; printf "ERROR: %s:%s: %s (exit %s)\n" \
  "${BASH_SOURCE[0]}" "$LINENO" "$BASH_COMMAND" "$status" >&2; \
  exit "$status"' ERR

# mouse_cluster_enrichment.R \
#   --pipeline-dir data/mouse/derivatives/v3/ \
#   --params-id 107 \
#   --gene-score 950
  
  mouse_cluster_enrichment.R \
  --pipeline-dir data/mouse/derivatives/v3/ \
  --params-id 107 \
  --gene-score 950 \
  --background-file "$PROJECTPATH/data/enrichment/sagittal_gene_table_normalized_filtered.csv" 
  
  # mouse_cluster_enrichment_no_andr.R \
  # --pipeline-dir data/mouse/derivatives/v3/ \
  # --params-id 107 \
  # --gene-score 950