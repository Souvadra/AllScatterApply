#ifndef DISTGRAPH_H
#define DISTGRAPH_H

#include "common.h"
#include <mpi.h>
#include <vector>
#include <string>
#include <tuple>
#include <iostream>

template <typename uintV, typename tuple_type> class DistributedReader;
template <typename uintV, typename tuple_type> class AuxillaryGraph; 

/* store as both distributed COO and CSR */
template <typename uintV = uint32_t, typename tuple_type = std::pair<uintV, uintV>>
class Graph {
    template<typename U, typename T> friend class DistributedReader;
public:
    MPI_Comm comm;
    int commsize, rank;

    /* init in distreader */
    size_t m, glob_m; /* local nedges, total nedges */
    std::vector<tuple_type> coo; 
    std::vector<uintV> nodeid_splits; 
    /* length p + 1: start node on each proc
    last entry is exclusive of last node id */

    size_t n, glob_n; /* local nverts, total nverts */
    std::vector<uintV> nodes;  
    std::vector<uintV> degrees; 
    std::vector<uint64_t> offsets; 
    std::vector<uintV> edges; 

    friend class AuxillaryGraph<uintV, tuple_type>;

    Graph();
    Graph(MPI_Comm comm);
    void read(const std::string& orig_file);
    void build_csr();
    void print_summary(int print_rank);
};

#endif