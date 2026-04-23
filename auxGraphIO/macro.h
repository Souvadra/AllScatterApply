#ifndef MACRO_H
#define MACRO_H

#include <chrono>
#include <iostream>
#include <mpi.h>
#define readtime 1

#define inittime double start_tm, end_tm, elapsed;
#define starttime start_tm = MPI_Wtime();
#define elaspedtime end_tm = MPI_Wtime();\
     elapsed = end_tm - start_tm;
#define msg(rank, msg) if (rank == 0) {\
    std::cout << msg << std::endl;\
}

template <typename uintV>
inline size_t choose(uintV n, uintV k){
    if (k == 0) return 1;
    return ((n * choose(n - 1, k - 1)) / k);
}

#endif //MACRO_H