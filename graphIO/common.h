#ifndef COMMON_H
#define COMMON_H

#include <iostream>
#include <cstdint>
#ifdef USE_SHMEM
#include <shmem.h>
#include "selector.h"
#endif

typedef enum DistributeType {
  BLOCKVERTEX,
  BLOCKEDGE
} distribute_t;

// enum MailBoxType {PUT};

#define GLOBALSEED 0x9E3779B97F4A7C15

inline uint64_t MurmurHash64A (uint64_t key, uint64_t seed) {
  const uint64_t m = 0xc6a4a7935bd1e995;
  const int r = 47;

  uint64_t h = seed ^ (8 * m);

  uint64_t k = key;
  k *= m; 
  k ^= k >> r; 
  k *= m; 
  
  h ^= k;
  h *= m; 

  h ^= h >> r; 
  h *= m; 
  h ^= h >> r; 

  return h;
}

#define CURR_PE shmem_my_pe()
#define TOTAL_PE shmem_n_pes()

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


#endif //COMMON_H
