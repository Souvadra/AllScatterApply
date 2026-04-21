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
- `fq2txtmaker.sh`

## Dependencies

- `../ASAP/` — `ASAP.h`, `ska_sort.h`.
- hclib + bale\_actor, OpenSHMEM, MPI.

## Input

Illumina paired-ended or single-ended FASTQ files. For simplicity of parallel I/O with FASTQ files, we preprocess the data and remove the header lines. To avoid confusion, we save these preprocessed files as .txt format (instead of the .fa/.fq). The user can run the `fq2txtmaker.sh` script to generate the header removed input files from a given an input FASTQ file.

## Build

```sh
make            # produces ./kmercount
make clean
```

### Compile-time variables
These are baked into the binary via `-D` flags in the `Makefile`. Override on the command line to rebuild with different values:

| Variable    | Default  | Meaning                                            |
|-------------|----------|----------------------------------------------------|
| `KMERLEN`   | `31`     | k-mer length.                                      |
| `PKTBUFLEN` | `32`     | Packet buffer length                               |
| `APPBUFLEN` | `100000` | Application buffer length                          |


### Runtime variables

| Flag                | Required | Default | Meaning                                             |
|---------------------|----------|---------|-----------------------------------------------------|
| `-f, --file`        | yes      | —       | Input file (header-stripped `.txt`, see **Input**). |
| `-r, --readlen`     | yes      | —       | Read length of each record in the input file.       |
| `-c, --mode`        | no       | `0`     | `1` = use merge(), `0` = skip merge().              |
| `-h, --help`        | no       | —       | Print usage and exit.                               |

## Run

```sh
srun -N <NODES> -n <RANKS> ./kmercount -f <reads.txt> -r <read_len> [-c <0|1>]
```