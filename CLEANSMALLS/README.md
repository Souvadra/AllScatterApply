# CLEANSMALLS — Remove small connected components from gRMAT graphs

Distributed BFT built on MPI with auxilary data structure. Driver reads a graph, runs `DistBFT::run()`, and reports iteration count + timing.
This program prints per-component counts to `cc_size_(input file name).mtx`, and writes a filtered graph to `filtered_(input file name).mtx` with components below a size threshold removed. 
## Contents

- `cleansmalls.cpp`
- `removesmall.h`

## Dependencies

- `../auxGraphIO/` — `distgraph.{h,cpp}`, `distreader.{h,cpp}`, `common.h`, `suffixsum.h`, `distauxil.h`, `macro.h`, `packbit.h`, `suffixsum.h`.

## Build

```sh
make            # produces ./cleansmalls
make clean
```

### Compile-time variables
Baked into the binary via `-D` flags in the `Makefile`. Override on the command line to rebuild with different values:
| Variable      | Default  | Meaning                                                                          |
|---------------|----------|----------------------------------------------------------------------------------|
| `CCTHRESH`   | `50`     | Size threshold of small components to be removed                                  |



### Runtime variables

| Arg          | Required | Default | Meaning                          |
|--------------|----------|---------|----------------------------------|
| `<filename>` | yes      | —       | MatrixMarket graph input path.   |


## Run

```sh
srun -N <NODES> -n <RANKS> ./cleansmalls <path/to/graph.mtx>
```