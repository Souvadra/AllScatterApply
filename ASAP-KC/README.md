# ASAP-KC — k-mer Counting

Distributed k-mer counter built on the ASAP pattern. Reads fasta/q files, scatters k-mers to their owner PE via ASAP, and produces per-PE k-mer count tables.

## Contents

- `kmercount.cpp`
- `kcounter.h`
- `kcounter_funcs.cpp`
- `asapkmer.cpp`
- `utils/kccommon.{hpp,cpp}`
- `utils/parser.hpp`
- `utils/fqreader/fqreader.{hpp,cpp}`

## Dependencies

- `../ASAP/` — `ASAP.h`, `ska_sort.h`.
- hclib + bale\_actor, OpenSHMEM, MPI.
- Does **not** use `graphIO/` or `lib/mxx/`.

## Build

From the repo root, source the environment once:

```sh
source ../oshem-slurm.sh
```

Then from this folder:

```sh
make            # produces ./kmercount
make clean
```

## Run

See `utils/parser.hpp` for the full CLI. Typical invocation:

```sh
srun -N <NODES> -n <RANKS> ./kmercount -f <reads.fq> -r <read_len> [-c <0|1>]
```