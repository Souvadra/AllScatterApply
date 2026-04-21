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
srun -N <NODES> -n <RANKS> ./cc <path/to/graph.mtx>
```