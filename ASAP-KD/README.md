# ASAP-KD — k-Core Decomposition

Distributed k-core decomposition built on the ASAP pattern. Driver reads a graph, runs `ASAPkcore::iterKCORE()` to a fixed point, and reports iteration count + timing.

## Contents

- `kcore.cpp`
- `asapkcore.h`

## Dependencies

- `../ASAP/` — `ASAP.h`, `ska_sort.h`.
- `../graphIO/` — `distgraph.{h,cpp}`, `distreader.{h,cpp}`, `common.h`, `suffixsum.h`.
- `../lib/mxx/` (via graphIO).
- hclib + bale\_actor, OpenSHMEM, MPI.

## Build

From the repo root, source the environment once:

```sh
source ../oshem-slurm.sh
```

Then from this folder:

```sh
make            # produces ./kcore
make clean
```

### Compile-time variables
Baked into the binary via `-D` flags in the `Makefile`. Override on the command line to rebuild with different values:

| Variable      | Default  | Meaning                                                                          |
|---------------|----------|----------------------------------------------------------------------------------|
| `PKTBUFLEN`   | `32`     | ASAP Packet buffer length                                                        |
| `APPBUFLEN`   | `100000` | ASAP Application buffer length                                                   |
| `CROSSOVER`   | `40`     | Iteration at which crossover between two strategies happens                      |
| `BITWIDTH`  | `32`     | Toggle to switch between 32/64-bit implementation       |


### Runtime variables

| Arg                  | Required | Default | Meaning                                                                       |
|----------------------|----------|---------|-------------------------------------------------------------------------------|
| `<filename>`         | yes      | —       | MatrixMarket graph input path.                                                |
| `<kcore_threshold>`  | no       | `20000` | maximum k-core value user wants to decompose the graph with.                  |

## Run

```sh
srun -N <NODES> -n <RANKS> ./kcore <path/to/graph.mtx> [kcore_threshold]
```