# gRMAT Step 2 — Remove Small Connected Components

Post-processing pass for graphs produced by [gRMATstep1](../gRMATstep1/). 
Reads the input graph, runs a distributed BFT (`DistBFT::run()`) to label connected components, and then:

1. Writes per-component sizes to `cc_size_<input filename>.mtx`.
2. Writes a filtered graph to `filtered_<input filename>.mtx` with all
   components smaller than `CCTHRESH` removed.

## Contents

- `cleansmalls.cpp` — driver.
- `distbft.h` — distributed BFT.
- `removesmall.h` — filter + writer for the pruned graph.
- `output.h` — per-component size output.
- `Makefile`

## Dependencies

- MPI
- C++17 compatible compiler
- `lib/mxx` (header-only MPI utilities).

## Build

```sh
make            # produces ./grmat2
make clean
```

### Compile-time variables

Baked into the binary via `-D` flags in the `Makefile`. Override on the command
line to rebuild with different values:

| Variable      | Default  | Meaning                                                 |
|---------------|----------|---------------------------------------------------------|
| `CCTHRESH`    | `50`     | Size threshold; components with fewer vertices are dropped. |
| `OUTPUT`      | `1`      | Emit `cc_size_<input>.mtx` when set.                    |
| `REMOVESMALL` | `1`      | Emit `filtered_<input>.mtx` when set.                   |

Example: `make CCTHRESH=100`

### Runtime variables

| Arg          | Required | Default | Meaning                          |
|--------------|----------|---------|----------------------------------|
| `<filename>` | yes      | —       | MatrixMarket graph input path.   |

## Run

```sh
srun -N <NODES> -n <RANKS> ./grmat2 <path/to/graph.mtx>
```

### Typical pipeline

```sh
# Step 1: generate an R-MAT graph with ~2^logcc components
srun -N 4 -n 96 ../gRMATstep1/build/grmat1 24 4 16 0.57 0.19 0.19 3636192443 9 65536 rmat_graph.mtx 1

# Step 2: drop components smaller than CCTHRESH
srun -N 4 -n 96 ./grmat2 rmat_graph.mtx
# -> cc_size_rmat_graph.mtx, filtered_rmat_graph.mtx
```
