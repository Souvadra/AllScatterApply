# gRMAT — Two-Step Synthetic Graph Pipeline

Generates synthetic R-MAT graphs with a controllable number of connected
components, then prunes the small components to produce a clean test graph.

| Stage | Folder | Binary | Role |
|-------|--------|--------|------|
| 1 | [`gRMATstep1/`](gRMATstep1/) | `grmat1` | Generate `2^logcc` disjoint R-MAT sub-graphs over a shared vertex space and write the union as a MatrixMarket (`.mtx`) edge list. |
| 2 | [`gRMATstep2/`](gRMATstep2/) | `grmat2` | Label connected components via distributed BFT and drop all components with fewer than `CCTHRESH` vertices; emit a per-component size file and a filtered graph. |

Step 2 consumes the output of step 1 directly.

## Example: end-to-end synthetic graph

Build both stages:

```sh
# Step 1 (CMake)
cd gRMATstep1 && mkdir -p build && cd build && cmake .. && make && cd ../..

# Step 2 (Makefile) — CCTHRESH controls the prune threshold
cd gRMATstep2 && make CCTHRESH=50 && cd ..
```

Run the pipeline on 4 nodes × 96 ranks:

```sh
# Generate a ~2^24-vertex R-MAT graph with 2^4 = 16 connected components
srun -N 4 -n 96 gRMATstep1/build/grmat1 24 4 16 0.57 0.19 0.19 3636192443 9 65536 rmat_graph.mtx 1

# Drop components smaller than CCTHRESH (= 50)
srun -N 4 -n 96 gRMATstep2/grmat2 rmat_graph.mtx
# Produces: cc_size_rmat_graph.mtx, filtered_rmat_graph.mtx
```

See [`gRMATstep1/README.md`](gRMATstep1/README.md) and
[`gRMATstep2/README.md`](gRMATstep2/README.md) for full argument lists and
compile-time options.