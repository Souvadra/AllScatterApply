# AUX-CC — Breadth-First Traversal

Distributed CC built on MPI with auxilary data structure. Driver reads a graph, runs `DistCC::run()`, and reports iteration count + timing.

## Contents

- `auxcc.cpp`
- `distcc.h`

## Dependencies

- `../auxGraphIO/` — `distgraph.{h,cpp}`, `distreader.{h,cpp}`, `common.h`, `suffixsum.h`, `distauxil.h`, `macro.h`, `packbit.h`, `suffixsum.h`.

## Build

```sh
make            # produces ./auxcc
make clean
```

### Runtime variables

| Arg          | Required | Default | Meaning                          |
|--------------|----------|---------|----------------------------------|
| `<filename>` | yes      | —       | MatrixMarket graph input path.   |

## Run

```sh
srun -N <NODES> -n <RANKS> ./auxcc <path/to/graph.mtx>
```