#!/bin/bash
# bigm.sh L... : run the exhaustive big-m sharing check for each L
cd "$(dirname "$0")" && mkdir -p out
for L in "$@"; do
  s=$(date +%s.%N)
  ./bin/bigm "$L" "${THREADS:-16}"
  printf '  (%.1f s wall)\n' "$(echo "$(date +%s.%N) - $s" | bc)"
done
