# MCORE — k-Core Decomposition (plain MPI)

Distributed k-core decomposition using MPI collectives, BSP counterpart to `ASAP-KD/`. Driver reads a graph, runs `MCORE::mpikcore()`, and reports iteration count + timing.

## Contents

- `mcore.cpp`
- `mcore.h`
- `corehelper.h`

## Dependencies

- `../graphIO/` — `distgraph.{h,cpp}`, `distreader.{h,cpp}`, `common.h`, `suffixsum.h`.
- `../ASAP/ska_sort.h`.
- `../lib/mxx/` (via graphIO).

## Build

```sh
make            # produces ./mcore
make clean
```

## Run

```sh
srun -N <NODES> -n <RANKS> ./mcore <path/to/graph.mtx> [kcore_threshold]
```

`kcore_threshold` caps the maximum k-core value during decomposition (default 20000). 
The vertex type is `uint32_t`, so the graph must fit in `UINT32_MAX` nodes.
