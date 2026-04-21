# AllScatterApply (ASAP)

Reference implementations of distributed graph and k-mer kernels built on the
**All-Scatter-Apply** pattern, using hclib + bale\_actor selectors over
OpenSHMEM / MPI.

## Layout

| Folder       | Contents                                                      |
|--------------|---------------------------------------------------------------|
| `ASAP/`      | Core `ASAP<...>` template and `ska_sort` header.              |
| `graphIO/`   | Parallel MatrixMarket reader + `Graph<>` CSR.                 |
| `ASAP-BFT/`  | Distributed Breadth-First Traversal.                          |
| `ASAP-CC/`   | Distributed Connected Components.                             |
| `ASAP-KD/`   | Distributed k-Core Decomposition (ASAP).                      |
| `MCORE/`     | Distributed k-Core Decomposition (MPI)                        |
| `ASAP-KC/`   | Distributed k-mer Counting (uses ASAP, no graphIO).           |
| `gRMAT/`     | Graph R-MAT generator.                                        |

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

## Build

> **OpenSHMEM library flag:** The Makefiles link with `-lsma`, which is the library flag for Cray OpenSHMEX. For a generic OpenSHMEM installation, replace `-lsma` with `-loshmem`.

Initialize the submodule (see above), then source the environment once
(clones + builds `bale` and `hclib` into your `$HOME` on first run):

```sh
source oshem-slurm.sh
```

Build everything:

```sh
make                 # builds ASAP-BFT, ASAP-CC, ASAP-KD, ASAP-KC, MCORE
make clean
```

Or build a single kernel:

```sh
make -C ASAP-BFT
make -C ASAP-KC
```

## Run

Each kernel folder's `README.md` documents its CLI. The graph kernels take a
MatrixMarket path; ASAP-KC takes fasta/q input.