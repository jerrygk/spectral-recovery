#!/bin/bash
# run.sh gpu|cpu L minM TAG  -> out/TAG.txt (lines), out/TAG.err (summary + wall time)
# gpu: bin/sqarray_gpu on the GPU; cpu: the reference bin/sqarray_cpu on 16 threads.
set -u
cd "$(dirname "$0")" && mkdir -p out
mode=$1 L=$2 minM=$3 tag=$4
start=$(date +%s.%N)
if [ "$mode" = gpu ]; then
  ./bin/sqarray_gpu "$L" "$minM" > "out/$tag.txt" 2> "out/$tag.err"
else
  ./bin/sqarray_cpu "$L" 16 "$minM" > "out/$tag.txt" 2> "out/$tag.err"
fi
rc=$?
end=$(date +%s.%N)
printf 'exit %d  wall %.2f s\n' "$rc" "$(echo "$end - $start" | bc)" >> "out/$tag.err"
cat "out/$tag.err"
