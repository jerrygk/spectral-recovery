#!/bin/bash
# cmp.sh L minM : sqarray (reference) vs GPU vs CPU sort-method vs CPU pair-method, sorted line diff
set -u
cd "$(dirname "$0")" && mkdir -p out
L=$1 M=$2
./bin/sqarray_cpu "$L" 16 "$M" > out/c_ref.txt 2> out/c_ref.err
./bin/sqarray_gpu "$L" "$M" > out/c_gpu.txt 2> out/c_gpu.err
./bin/sqarray_gpu "$L" "$M" --cpu 16 > out/c_sort.txt 2> out/c_sort.err
./bin/sqarray_gpu "$L" "$M" --cpu-pairs 16 > out/c_pairs.txt 2> out/c_pairs.err
for f in ref gpu sort pairs; do sort "out/c_$f.txt" > "out/c_$f.sorted"; printf '%-6s %5d lines  %s\n' "$f" "$(wc -l < "out/c_$f.txt")" "$(md5sum < "out/c_$f.sorted" | cut -c1-32)"; done
for f in gpu sort pairs; do if cmp -s out/c_ref.sorted "out/c_$f.sorted"; then echo "ref vs $f: IDENTICAL"; else echo "ref vs $f: DIFFER"; diff out/c_ref.sorted "out/c_$f.sorted" | head -5; fi; done
tail -n 3 out/c_gpu.err
