# GPU search for square arrays (CUDA)

`src/sqarray_gpu.cu` solves the same problem as `../sqarray.cpp` and prints its results in the same format, but it organises the work differently, so each program checks the other. An output line

```
c T= t1 t2 t3 t4  M= m1 ... mc
```

means that every `m_j + t_l²` is a perfect square, with `0 ≤ t1 < t2 < t3 < t4 ≤ L` and `0 < m1 < ... < mc`. Together with `0`, the values `m_j` form one side of a square array and the squares `t_l²` the other.

## Method

Fix `t1` and let `M(t)` be the set of all `m > 0` for which `m + t1²` and `m + t²` are both squares. Its elements are read off from the divisors of `t² − t1²`.

1. The GPU writes one entry `(t1, m, t)` for every `t ≤ L` and every `m` in `M(t)`.
2. It sorts all entries by `(t1, m)` with a radix sort from CUB. For every `m` reached by three or more values of `t`, it emits one key `(t1, ta, tb)` for each pair of those values.
3. A second sort counts the keys. A pair `(ta, tb)` survives only if at least `minM` values of `m` reach it.
4. The CPU joins the surviving pairs into 4-sets `t1 < t2 < t3 < t4`. It recomputes each 4-set from scratch in 128-bit integer arithmetic and prints it only if at least `minM` values of `m` are common to all four.

`--cpu N` runs the same method on the CPU alone, and `--cpu-pairs N` runs the per-pair method of `sqarray.cpp` in 128-bit arithmetic. Both serve as references.

## Build and run

The build needs the CUDA toolkit (nvcc with its bundled CUB) and an NVIDIA GPU. The architecture flag below is for an RTX 30-series card.

```
mkdir -p bin
nvcc -O3 -std=c++17 -arch=sm_86 -lineinfo -Xcompiler -O3,-march=native,-pthread -o bin/sqarray_gpu src/sqarray_gpu.cu
g++ -O3 -std=c++20 -march=native -pthread -o bin/sqarray_cpu ../sqarray.cpp
g++ -O3 -march=native -pthread -o bin/bigm src/bigm.cpp

./run.sh gpu 50000 5 s50000                     # one run, output in out/s50000.txt
./long.sh 200000 5 s200000 --ecap 30000000 --pcap 100000000
python3 recheck.py 200000 5 out/s200000.txt      # exact recheck with Python integers
python3 planted.py 200000 out/s200000.txt        # scale factor of every line
./bigm.sh 100000 200000 > bigm.txt               # needs only a C++ compiler, seconds on a laptop
grep "shared by 3" bigm.txt | python3 bigm_quads.py 200000 > bigm_quads.txt
```

`bigm` needs no GPU. On macOS, build it with `clang++ -O3 -std=c++17 -pthread -o bin/bigm src/bigm.cpp`. Its outputs are kept in `bigm.txt` and `bigm_quads.txt`.

| File | Purpose |
|---|---|
| `run.sh` | one run of the GPU program or of the CPU reference |
| `long.sh` | a resumable long run with a checkpoint, which pauses the GPU while it reads 87 °C or more |
| `cmp.sh` | compares `sqarray.cpp`, the GPU program, `--cpu` and `--cpu-pairs` line by line |
| `band.sh`, `band_pairs.sh` | the same comparison on a band of values of `t1` |
| `recheck.py` | checks every line exactly and, with `--primitive`, compares the primitive arrays with a JSON list |
| `planted.py` | prints the scale factor of every line and checks that every multiple of Levinstein's array within range is found |
| `src/bigm.cpp`, `bigm.sh`, `bigm_quads.py` | an exhaustive check that no `m ≥ 2⁶⁴` can occur in a line with two or more values of `m` |

The Python scripts use only the standard library.

## Results

The runs used nvcc 13.2 and g++ 13.3 on Ubuntu 24.04 under WSL2, with a GeForce RTX 3060 Laptop GPU (6 GB).

- With `minM = 3`, `cmp.sh` found all four methods (`sqarray.cpp`, the GPU program, `--cpu` and `--cpu-pairs`) identical at `L = 2000` (102 lines, sorted md5 `2382973a0475b8c3d9fb4b6fdd2adaf5`) and at `L = 8000` (2105 lines, sorted md5 `bce16ed25e972594894face6c4754fa1`). These md5s are those of the sorted `../s2000_4x4.txt` and `../s8000_4x4.txt`, which `sqarray.cpp` wrote on a different machine.
- The lines of the `L = 200000` run with `t4 ≤ 50000` are identical to `../s50000_6x4.txt`, the output of `sqarray.cpp` with `L = 50000` and `minM = 5`, which is a single line (Levinstein's array).
- With `L = 200000` and `minM = 5`, the run took 68 minutes. Its eight lines are in `../s200000_6x4_gpu.txt` and a summary is in `../s200000_6x4_gpu.log`. Every line has exactly five values of `m`, so there is no `(7,4)` array with `t4 ≤ 200000`. Five lines are Levinstein's `(6,4)` array with `t` multiplied by `c` and `m` by `c²` for `c = 1, ..., 5`. The other three are primitive `(6,4)` arrays that lie outside the range searched by Levinstein.
- `bigm` asks whether some `m ≥ 2⁶⁴` lies in `M(t)` for three or more values of `t`, as every `m` of an output line must. For `L = 100000` no such `m` exists. For `L = 200000` there are 14, and `bigm_quads.py` shows that each of them is the only `m` common to its four values of `t`. So no line with two or more values of `m` can contain an `m ≥ 2⁶⁴`, and a program that holds `m` in 64 bits, as `sqarray.cpp` does, misses nothing in this range.
