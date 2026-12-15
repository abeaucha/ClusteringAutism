#!/bin/bash

set -Eeuo pipefail

trap 'status=$?; printf "ERROR: %s:%s: %s (exit %s)\n" \
  "${BASH_SOURCE[0]}" "$LINENO" "$BASH_COMMAND" "$status" >&2; \
  exit "$status"' ERR

# Pipeline with String-augmented gene network as background set
# mouse_cluster_enrichment.R \
#   --pipeline-dir data/mouse/derivatives/v3/ \
#   --params-id 107 \
#   --gene-score 950
  
  # Pipeline with full protein-coding set as background set
  mouse_cluster_enrichment.R \
  --pipeline-dir data/mouse/derivatives/v3/ \
  --params-id 107 \
  --gene-score 950 \
  --background-file "$PROJECTPATH/data/enrichment/sagittal_gene_table_normalized_filtered.csv" 
  
  # mouse_cluster_enrichment_no_andr.R \
  # --pipeline-dir data/mouse/derivatives/v3/ \
  # --params-id 107 \
  # --gene-score 950