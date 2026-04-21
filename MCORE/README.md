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

### Compile-time variables
Baked into the binary via `-D` flags in the `Makefile`. Override on the command line to rebuild with different values:

| Variable      | Default  | Meaning                                               |
|---------------|----------|-------------------------------------------------------|
| `BITWIDTH`  | `32`     | Toggle to switch between 32/64-bit implementation       |

### Runtime variables

| Arg          | Required | Default | Meaning                          |
|--------------|----------|---------|----------------------------------|
| `<filename>` | yes      | —       | MatrixMarket graph input path.   |
| `<kcore_threshold>`  | no       | `20000` | maximum k-core value user wants to decompose the graph with.  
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
