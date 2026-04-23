# auxGraphIO

Distributed graph input + CSR construction. Shared by `AUXBFT/`, `AUXCC/`, and `CLEANSMALLS/`.

## Contents

- `common.h`
- `distgraph.h` / `distgraph.cpp`
- `distreader.h` / `distreader.cpp`
- `distauxil.h`
- `macro.h`
- `packbit.h`
- `suffixsum.h`.
- `suffixsum.h`

## Dependencies

- MPI, 
- `lib/mxx` (top-level submodule) — `samplesort`, `comm`, `partition`, `shift`, `distribution`, plus the `mxx::exscan` used by `suffixsum.h`.

## Usage

This folder has no standalone executable. Downstream kernels compile its `.cpp` files in-line:

```make
GRAPHIO_SRC = $(ROOT)/auxGraphIO/distgraph.cpp $(ROOT)/auxGraphIO/distreader.cpp
GRAPHIO_INC = -I$(ROOT)/auxGraphIO -I$(ROOT)/lib/mxx/include -I$(ROOT)/lib/mxx/ext
```