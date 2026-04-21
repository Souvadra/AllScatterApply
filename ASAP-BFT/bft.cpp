#include <mpi.h>
#include <omp.h>
#include <random>
#include <iostream>
#include <vector>

#include <shmem.h>
#include "selector.h"

#include "asapbft.h"
#include "distgraph.h"

#ifndef UINTV_WIDTH
#define UINTV_WIDTH 32
#endif
#if UINTV_WIDTH == 64
  using uintV = uint64_t;
#elif UINTV_WIDTH == 32
  using uintV = uint32_t;
#else
  #error "UINTV_WIDTH must be 32 or 64"
#endif

#define TIMER 1
#define VERBOSE 1

int main(int argc, char *argv[]) {
  int rank, nprocs;
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

  shmem_init();
  const char *deps[] = {"system", "bale_actor"};

  hclib::launch(deps, 2, [=] {

    #if TIMER
      inittime;
      double global_elasped = 0;
    #endif

    if(argc < 2){
      std::cout << "Usage: " << argv[0] << " <filename>" << std::endl;
      return -1;
    }

    std::string filepath = argv[1];
    std::string filename = filepath.substr(filepath.find_last_of("/\\") + 1);
    if(rank == 0){
      std::cout << "Commsize: " << nprocs << std::endl;
      std::cout << "Input file: " << filename << std::endl;
    }

    #if VERBOSE
      if(rank == 0) std::cout << "Read input + build CSR ..." << std::endl;
    #endif
    #if TIMER
      MPI_Barrier(MPI_COMM_WORLD);
      starttime;
    #endif
      Graph<uintV, std::pair<uintV, uintV>> G;
      G.read(argv[1]);
    #if TIMER
      MPI_Barrier(MPI_COMM_WORLD);
      elaspedtime;
      if(rank == 0){ 
        std::cout << "I/O + Partitioning + CSR Building in " << elapsed << " seconds." << std::endl;
      }
    #endif 
    #if VERBOSE
    G.print_summary(0);
    #endif
  
    /***********************************************************************/
    #if VERBOSE
      if(rank == 0) {
        std::cout << "ASAP BFT" << std::endl;
        std::cout << "AppBuf Length : " << APPBUFLEN << std::endl;
        std::cout << "PktBuf Length : " << PKTBUFLEN << std::endl;
      }
    #endif
    #if TIMER
      MPI_Barrier(MPI_COMM_WORLD);
      starttime;
    #endif 
    ASAPBFT<uintV>  asapbft(G);
    int iteractor = asapbft.iterBFT();
    #if TIMER
      MPI_Barrier(MPI_COMM_WORLD);
      elaspedtime;
      if(rank == 0){
        std::cout << "BFT ran for " << iteractor << " iterations." << std::endl;
        std::cout << "ASAP BFT Time: " << elapsed << " seconds." << std::endl;
      }
    #endif

    return 0; 
  });

  shmem_finalize();
  return 0;
}
