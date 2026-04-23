# graphIO

Distributed graph input + CSR construction. Shared by `ASAP-BFT/`, `ASAP-CC/`, `ASAP-KD/`, and `MCORE/`.

## Contents

- `common.h`
- `distgraph.h` / `distgraph.cpp`
- `distreader.h` / `distreader.cpp`
- `suffixsum.h`

## Dependencies

- MPI, OpenSHMEM, hclib + bale\_actor (for `selector.h` / `TOTAL_PE`).
- `lib/mxx` (top-level submodule) — `samplesort`, `comm`, `partition`, `shift`, `distribution`, plus the `mxx::exscan` used by `suffixsum.h`.

## Usage

This folder has no standalone executable. Downstream kernels compile its `.cpp` files in-line:

```make
GRAPHIO_SRC = $(ROOT)/graphIO/distgraph.cpp $(ROOT)/graphIO/distreader.cpp
GRAPHIO_INC = -I$(ROOT)/graphIO -I$(ROOT)/lib/mxx/include -I$(ROOT)/lib/mxx/ext
```
