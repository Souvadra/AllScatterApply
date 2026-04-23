#include <mpi.h>
#include <random>
#include <iostream>
#include <vector>
#include <cassert>

#include "macro.h"
#include "distgraph.h"
#include "distbft.h"
#include "distauxil.h"
#include "removesmall.h"
#include "output.h"

#define TIMER 1
#define VERBOSE 0

#ifndef OUTPUT
#define OUTPUT 1
#endif
#ifndef REMOVESMALL
#define REMOVESMALL 1
#endif 


int main(int argc, char *argv[]) {
  int rank, nprocs;
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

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

  /***********************************************************************/
  #if VERBOSE
    if(rank == 0) std::cout << "Read input + build CSR ..." << std::endl;
  #endif
  #if TIMER
    MPI_Barrier(MPI_COMM_WORLD);
    starttime;
  #endif
    Graph<uint32_t, std::pair<uint32_t, uint32_t>> G;
    G.read(argv[1]);
  #if TIMER
    MPI_Barrier(MPI_COMM_WORLD);
    elaspedtime;
    if(rank == 0){ 
      std::cout << "Read input + Built CSR in " << elapsed << " seconds." << std::endl;
    }
  #endif 
  #if VERBOSE
  G.print_summary(0);
  #endif
  /***********************************************************************/
  #if VERBOSE
    if(rank == 0) std::cout << "Build m2m data structure ..." << std::endl;
  #endif
  #if TIMER
    MPI_Barrier(MPI_COMM_WORLD);
    starttime;
  #endif 
  AuxillaryGraph<uint32_t, std::pair<uint32_t, uint32_t>>  AG (G);
  #if TIMER
    MPI_Barrier(MPI_COMM_WORLD);
    elaspedtime;
    double m2mtime;
    if(rank == 0){ 
      m2mtime = elapsed;
      // std::cout << "Built m2m data structure in " << elapsed << " seconds." << std::endl;
    }
  #endif 
  /***********************************************************************/
  #if VERBOSE
    if(rank == 0) std::cout << "Distributed BFT" << std::endl;
  #endif
  #if TIMER
    MPI_Barrier(MPI_COMM_WORLD);
    starttime;
  #endif 
  DistBFT<uint32_t, std::pair<uint32_t, uint32_t>>  lvlbft (G, AG);
  int iter = lvlbft.run();
  #if TIMER
    MPI_Barrier(MPI_COMM_WORLD);
    elaspedtime;
    if(rank == 0){ 
      std::cout << "BFT ran for " << iter << " iterations." << std::endl;
      // std::cout << "Distributed BFT Time: " << elapsed << " seconds." << std::endl;
      std::cout << "Total BFT Time: " << (m2mtime + elapsed) << " seconds." << std::endl;
    }
  #endif 
  /***********************************************************************/
  #if OUTPUT
    if (rank == 0) std::cout << "**********************" << std::endl;
    OutputCC<uint32_t, std::pair<uint32_t, uint32_t>> OC (lvlbft);
    OC.output_cc_result(filename);
    MPI_Barrier(MPI_COMM_WORLD);
    if (rank == 0) std::cout << "CC counts printed in parallel" << std::endl;
  #endif

  #if REMOVESMALL
    int cc_threshold = CCTHRESH;
    if (rank == 0) std::cout << "**********************" << std::endl;
    RemoveCC<uint32_t, std::pair<uint32_t, uint32_t>> RCC(lvlbft);
    RCC.remove_small_components(filename, cc_threshold);
    MPI_Barrier(MPI_COMM_WORLD);
    if (rank == 0) std::cout << "Removed cc smaller than " << cc_threshold << " elements" << std::endl;
  #endif 


  MPI_Finalize();
  return 0;
}
