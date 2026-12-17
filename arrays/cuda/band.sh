#!/bin/bash
# band.sh L minM T1START T1END : GPU vs CPU sort-method (pure C++, native 128-bit keys) on a t1 band
set -u
cd "$(dirname "$0")" && mkdir -p out
L=$1 M=$2 a=$3 b=$4
./bin/sqarray_gpu "$L" "$M" --start "$a" --end "$b" > out/band_gpu.txt 2> out/band_gpu.err
./bin/sqarray_gpu "$L" "$M" --start "$a" --end "$b" --cpu 16 > out/band_cpu.txt 2> out/band_cpu.err
tail -n 3 out/band_gpu.err; tail -n 1 out/band_cpu.err
sort out/band_gpu.txt > out/band_gpu.sorted; sort out/band_cpu.txt > out/band_cpu.sorted
if cmp -s out/band_gpu.sorted out/band_cpu.sorted; then echo "band GPU vs CPU: IDENTICAL ($(wc -l < out/band_gpu.txt) lines)"; else echo "band GPU vs CPU: DIFFER"; diff out/band_gpu.sorted out/band_cpu.sorted | head; fi
# lines that contain an m >= 2^64 = 18446744073709551616 (20 digits, or 20 digits and larger)
awk '{ for (i = 8; i <= NF; i++) if (length($i) > 20 || (length($i) == 20 && $i >= "18446744073709551616")) { n++; break } } END { print "lines with some m >= 2^64:", n + 0 }' out/band_gpu.txt
