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
| `APPBUFLEN` | `100000` | ASAP packet-batch size before flush (from `ASAP.h`).                             |
| `CROSSOVER`   | `40`     | Iteration at which `iterKCORE` switches from the normal path to `tinyhist` path. |

### Runtime variables

| Arg                  | Required | Default | Meaning                                                                       |
|----------------------|----------|---------|-------------------------------------------------------------------------------|
| `<filename>`         | yes      | —       | MatrixMarket graph input path.                                                |
| `<kcore_threshold>`  | no       | `20000` | Cap on per-vertex histogram size inside `computeindex` / `tinyhist::init`.    |

## Run

```sh
srun -N <NODES> -n <RANKS> ./kcore <path/to/graph.mtx> [kcore_threshold]
```