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

### Compile-time variables
Baked into the binary via `-D` flags in the `Makefile`. Override on the command line to rebuild with different values:

| Variable      | Default  | Meaning                                               |
|---------------|----------|-------------------------------------------------------|
| `PKTBUFLEN` | `32`     | ASAP Packet buffer length                               |
| `APPBUFLEN` | `100000` | ASAP Application buffer length                          |
| `BITWIDTH`  | `32`     | Toggle to switch between 32/64-bit implementation       |

### Runtime variables

| Arg          | Required | Default | Meaning                          |
|--------------|----------|---------|----------------------------------|
| `<filename>` | yes      | —       | MatrixMarket graph input path.   |

## Run

```sh
srun -N <NODES> -n <RANKS> ./bft <path/to/graph.mtx>
```