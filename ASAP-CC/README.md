# ASAP-CC — Connected Components

Distributed connected-components built on the ASAP pattern. Driver reads a graph, runs `ASAPCC::iterCC()`, and reports iteration count + timing.

## Contents

- `cc.cpp`
- `asapcc.h`

## Dependencies

- `../ASAP/` — `ASAP.h`, `ska_sort.h`.
- `../graphIO/` — `distgraph.{h,cpp}`, `distreader.{h,cpp}`, `common.h`, `suffixsum.h`.

## Build

```sh
make            # produces ./cc
make clean
```

## Run

```sh
srun -N <NODES> -n <RANKS> ./cc <path/to/graph.mtx>
```