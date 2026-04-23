# AllScatterApply (ASAP)

Reference implementations of distributed-memory **All-Scatter-Apply** primitive and applications built on top of it.

## Layout

| Folder         | Contents                                                      |
|----------------|---------------------------------------------------------------|
| `ASAP/`        | Core `ASAP<...>` template and `ska_sort` header.              |
| `graphIO/`     | Parallel MatrixMarket reader + `Graph<>` CSR (for ASAP).      |
| `auxGraphIO/`  | Parallel MatrixMarket reader + auxiliary m2m data structure.  |
| `ASAP-BFT/`    | Distributed Breadth-First Traversal (ASAP).                   |
| `ASAP-CC/`     | Distributed Connected Components (ASAP).                      |
| `ASAP-KD/`     | Distributed k-Core Decomposition (ASAP).                      |
| `ASAP-KC/`     | Distributed k-mer Counting (ASAP).                            |
| `AUXBFT/`      | Distributed Breadth-First Traversal (MPI + auxiliary m2m).    |
| `AUXCC/`       | Distributed Connected Components (MPI + auxiliary m2m).       |
| `MCORE/`       | Distributed k-Core Decomposition (MPI).                       |
| `GRMAT/`       | Two-step synthetic gRMAT graph pipeline .                     |

Each kernel folder has its own `Makefile` and `README.md` and can be built
independently.

## Submodules

This repo vendors two third-party dependencies as git submodules:

| Submodule   | Path         | Upstream                              | Used by       |
|-------------|--------------|---------------------------------------|---------------|
| `mxx`       | `lib/mxx`    | https://github.com/patflick/mxx.git   | `graphIO/`    |
| `rmat`      | `lib/rmat`   | https://github.com/lorenzhs/rmat.git  | `gRMAT/`      |

```sh
# either at clone time:
git clone --recurse-submodules <repo-url>

# or after cloning:
git submodule update --init --recursive
```

## Prerequisites

The [HClib Actor runtime system](https://hclib-actor.cc.gatech.edu) must be installed before compiling any kernel. Follow the instructions on that site first.

## Compile and Run

> **OpenSHMEM library flag:** The Makefiles link with `-lsma`, which is the library flag for Cray OpenSHMEX. For a generic OpenSHMEM installation, replace `-lsma` with `-loshmem`.

Each application has it's own `README.md` that documents its compilation and execution information. The graph kernels take a
MatrixMarket path; ASAP-KC takes header removed fastq input.
