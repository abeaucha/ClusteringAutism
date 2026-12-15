#!/bin/bash

set -Eeuo pipefail

trap 'status=$?; printf "ERROR: %s:%s: %s (exit %s)\n" \
  "${BASH_SOURCE[0]}" "$LINENO" "$BASH_COMMAND" "$status" >&2; \
  exit "$status"' ERR

# Size of permutations batch
batch_size=1000

# Total number of permutations
B=10000
# B=1000

for seed_start in $(seq 1 "$batch_size" "$((B - batch_size + 1))"); do

    echo "Starting permutation batch at seed $seed_start"

   # Pipeline with String-augmented gene network as background set
   # permute_mouse_cluster_enrichment.r \
   #     --pipeline-dir "$PROJECTPATH/data/mouse/derivatives/v3/" \
   #     --params-id 107 \
   #     --gene-score 950 \
   #     --seed-start "$seed_start" \
   #     --equal-clusters false \
   #     --output-dir "$PROJECTPATH/data/mouse/derivatives/v3/107/enrichment/StringDB_12.0_Bader_2025/950/permutations/" \
   #     --n-permutations "$batch_size" \
   #     --n-workers 32
       
       # Pipeline with full protein-coding set as background set
     permute_mouse_cluster_enrichment.r \
       --pipeline-dir "$PROJECTPATH/data/mouse/derivatives/v3/" \
       --params-id 107 \
       --gene-score 950 \
       --background-file "$PROJECTPATH/data/enrichment/sagittal_gene_table_normalized_filtered.csv" \
       --seed-start "$seed_start" \
       --equal-clusters false \
       --output-dir "$PROJECTPATH/data/mouse/derivatives/v3/107/enrichment_full_background/StringDB_12.0_Bader_2025/950/permutations/" \
       --n-permutations "$batch_size" \
       --n-workers 32
       
   # permute_mouse_cluster_enrichment_no_andr.r \
   #     --pipeline-dir "$PROJECTPATH/data/mouse/derivatives/v3/" \
   #     --params-id 107 \
   #     --gene-score 950 \
   #     --seed-start "$seed_start" \
   #     --equal-clusters false \
   #     --output-dir "$PROJECTPATH/data/mouse/derivatives/v3/107/enrichment/StringDB_12.0_Bader_2025/950/permutations_no_andr/" \
   #     --n-permutations "$batch_size" \
   #     --n-workers 32

done

