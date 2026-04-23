# gRMAT Step 1 — Parallel R-MAT Graph Generator

Generates a distributed gRMAT graph and writes it in MatrixMarket (`.mtx`) format.The generator produces `2^logcc` disjoint R-MAT sub-graphs (each drawn with the same `(a, b, c)` parameters over a shared vertex space), which together form the connected components of the final graph. The output is the input expected by [gRMATstep2](../gRMATstep2/), which removes sub-threshold components.

## Contents

- `src/grmat.cpp`
- `CMakeLists.txt`

## Dependencies

- MPI
- CMake 3.9.2 or higher
- C++17 compatible compiler
- OpenMP
- `lib/mxx`, `lib/rmat` submodules (vendored at the repo root)

## Build

```sh
mkdir build
cd build
cmake ..
make
```

## Run

```sh
srun -N 4 -n 96 grmat1 24 4 16 0.57 0.19 0.19 3636192443 9 65536 rmat_graph.mtx 1
```

### Command Line Options (positional)

| Arg         | Default              | Meaning                                                   |
|-------------|----------------------|-----------------------------------------------------------|
| `logn`      | `20`                 | log2 of the number of vertices (`2^logn` vertices total). |
| `logcc`     | `4`                  | log2 of the number of connected components generated.     |
| `edges`     | `10000000`           | Average edges per vertex.                                 |
| `a`         | `0.57`               | R-MAT parameter `a`.                                      |
| `b`         | `0.19`               | R-MAT parameter `b`.                                      |
| `c`         | `0.19`               | R-MAT parameter `c`.                                      |
| `seed`      | `3636192443`         | Random seed.                                              |
| `depth`     | `9`                  | R-MAT table depth.                                        |
| `blocksize` | `65536`              | Block size for parallel generation.                       |
| `output`    | `rmat_graph.txt`     | Output file name (`.mtx` format, 1-indexed).              |
| `threads`   | `1`                  | OpenMP threads per MPI rank.                              |

### Output

- Header: `|V| |V| |E|` on the first line.
- One edge per subsequent line, `src dst` (1-indexed, de-duplicated and
  self-loops removed).
- The graph contains roughly `2^logcc` connected components; feed the file to
  `gRMATstep2` to drop components below a chosen size threshold.

## Libraries Used

- **mxx**: Header-only MPI utilities (sample sort, shift, distribution).
- **rmat**: R-MAT graph generator with various optimizations.
- **tlx**: Command-line parsing and utilities (included with rmat).