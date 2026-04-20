# gRMAT — Parallel R-MAT Graph Generator

## Contents

- `grmat.cpp`

## Dependencies

- MPI
- CMake 3.9.2 or higher
- C++17 compatible compiler
- OpenMP

## Build

```sh
mkdir build
cd build
cmake ..
make
```

## Run

```sh
mpirun -np 4 ./grmat [options]
```

### Command Line Options

- `logn`: log of number of vertices (default: 20, meaning 2^20 = ~1M vertices)
- `edges`: number of edges to generate (default: 10000000)
- `a`: RMAT parameter a (default: 0.57)
- `b`: RMAT parameter b (default: 0.19)
- `c`: RMAT parameter c (default: 0.19)
- `seed`: random seed (default: 3636192443)
- `depth`: table depth (default: 9)
- `blocksize`: block size for parallelisation (default: 65536)
- `output`: output file name (default: rmat_graph.txt)
- `threads`: number of threads per MPI rank (default: 1)
- `gather`: gather all edges to rank 0 for output (default: false)

### Example

```sh
srun -N 4 -n 96 grmat 24 0 16 0.57 0.19 0.19 3636192443 9 65536 rmat_graph.txt 1
```

## Libraries Used

- **mxx**: Header-only MPI utilities library
- **rmat**: R-MAT graph generator library with various optimizations
- **tlx**: Command line parsing and utilities (included with rmat)
