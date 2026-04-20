# gRMAT: Parallel R-MAT Graph Generator

A parallel R-MAT graph generator using MPI, based on the `mxx` and `rmat` libraries.

## Dependencies

- MPI (Message Passing Interface)
- CMake 3.9.2 or higher
- C++17 compatible compiler
- OpenMP (for threading support)

## Building

1. Clone or ensure you have the project structure with `mxx/` and `rmat/` subdirectories
2. Create a build directory and compile:

```bash
mkdir build
cd build
cmake ..
make -j$(nproc)
```

## Usage

Run the parallel R-MAT generator with MPI:

```bash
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

Generate a graph with 2^22 vertices and 50M edges using 8 MPI processes:

```bash
mpirun -np 8 ./grmat 22 50000000 --threads 2 --output large_graph.txt
```

## Output

- If `--gather` is specified: All edges are collected on rank 0 and written to a single file
- If `--gather` is not specified: Each MPI rank writes its portion to `<output_file>.rank_<rank>`

## Performance

The generator uses:
- MPI for distributed generation across multiple processes
- OpenMP for threading within each MPI process
- Optimized R-MAT algorithm with configurable table depth and block size

## Libraries Used

- **mxx**: Header-only MPI utilities library
- **rmat**: R-MAT graph generator library with various optimizations
- **tlx**: Command line parsing and utilities (included with rmat)
