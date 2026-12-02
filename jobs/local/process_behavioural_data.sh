#!/bin/bash

set -Eeuo pipefail

trap 'status=$?; printf "ERROR: %s:%s: %s (exit %s)\n" \
  "${BASH_SOURCE[0]}" "$LINENO" "$BASH_COMMAND" "$status" >&2; \
  exit "$status"' ERR

# Process POND-SickKids behavioural data
process_behavioural_data.R \
  --pipeline-dir data/human/derivatives/v3/ \
  --params-id 700 \
  --input-dir data/human/registration/v3/subject_info

# Process HBN behavioural data
process_behavioural_data.R \
  --pipeline-dir data/human/derivatives/v3/ \
  --params-id 013 \
  --input-dir data/human/registration/v3/subject_info