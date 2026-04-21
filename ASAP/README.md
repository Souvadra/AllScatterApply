# ASAP

Header-only library implementing the All-Scatter-Apply pattern.

## Contents

- `ASAP.h` — generic `ASAP<...>` template class implementation using HClib Actor runtime library as the communication backend.
- `ska_sort.h` — fast radix sort (by Malte Skarupke) used inside `ASAP.h`.

## Usage

This folder has no sources to compile. Downstream kernels include these headers directly:

```make
ASAP = -I$(ROOT)/ASAP
```

See `ASAP-BFT/`, `ASAP-CC/`, `ASAP-KD/`, and `ASAP-KC/` for concrete instantiations.