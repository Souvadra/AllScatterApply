# AUX-BFT — Breadth-First Traversal

Distributed BFT built on MPI with auxilary data structure. Driver reads a graph, runs `DistBFT::run()`, and reports iteration count + timing.

## Contents

- `auxbft.cpp`
- `distbft.h`

## Dependencies

- `../auxGraphIO/` — `distgraph.{h,cpp}`, `distreader.{h,cpp}`, `common.h`, `suffixsum.h`, `distauxil.h`, `macro.h`, `packbit.h`, `suffixsum.h`.

## Build

```sh
make            # produces ./auxbft
make clean
```

### Runtime variables

| Arg          | Required | Default | Meaning                          |
|--------------|----------|---------|----------------------------------|
| `<filename>` | yes      | —       | MatrixMarket graph input path.   |

## Run

```sh
srun -N <NODES> -n <RANKS> ./auxbft <path/to/graph.mtx>
```