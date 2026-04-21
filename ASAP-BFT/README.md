# ASAP-BFT — Breadth-First Traversal

Distributed BFT built on the ASAP pattern. Driver reads a graph, runs `ASAPBFT::iterBFT()`, and reports iteration count + timing.

## Contents

- `bft.cpp`
- `asapbft.h`

## Dependencies

- `../ASAP/` — `ASAP.h`, `ska_sort.h`.
- `../graphIO/` — `distgraph.{h,cpp}`, `distreader.{h,cpp}`, `common.h`, `suffixsum.h`.

## Build

```sh
make            # produces ./bft
make clean
```

## Run

```sh
srun -N <NODES> -n <RANKS> ./bft <path/to/graph.mtx>
```