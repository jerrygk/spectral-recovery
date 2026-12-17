#!/bin/bash
# band_pairs.sh L minM T1START T1END : GPU vs sqarray's per-pair method in 128 bits (--cpu-pairs)
set -u
cd "$(dirname "$0")" && mkdir -p out
L=$1 M=$2 a=$3 b=$4
./bin/sqarray_gpu "$L" "$M" --start "$a" --end "$b" > out/bp_gpu.txt 2> out/bp_gpu.err
s=$(date +%s.%N)
./bin/sqarray_gpu "$L" "$M" --start "$a" --end "$b" --cpu-pairs 16 > out/bp_pairs.txt 2> out/bp_pairs.err
printf 'per-pair reference wall %.1f s\n' "$(echo "$(date +%s.%N) - $s" | bc)"
tail -n 3 out/bp_gpu.err; tail -n 1 out/bp_pairs.err
sort out/bp_gpu.txt > out/bp_gpu.sorted; sort out/bp_pairs.txt > out/bp_pairs.sorted
if cmp -s out/bp_gpu.sorted out/bp_pairs.sorted; then echo "band GPU vs per-pair 128-bit: IDENTICAL ($(wc -l < out/bp_gpu.txt) lines, md5 $(md5sum < out/bp_gpu.sorted | cut -c1-32))"; else echo "band GPU vs per-pair 128-bit: DIFFER"; diff out/bp_gpu.sorted out/bp_pairs.sorted | head; fi
