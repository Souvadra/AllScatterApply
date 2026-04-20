#ifndef DISTGRAPH_H
#define DISTGRAPH_H

#include "common.h"
#include <mpi.h>
#include <vector>
#include <string>
#include <tuple>
#include <iostream>

template <typename uintV, typename tuple_type> class DistributedReader;

template <typename uintV = uint32_t, typename tuple_type = std::pair<uintV, uintV>>
class Graph {
    template<typename U, typename T> friend class DistributedReader;
public:
    MPI_Comm comm;
    int commsize, rank;

    size_t m, glob_m; /* local nedges, total nedges (init in reader)*/
    std::vector<tuple_type> coo; 

    size_t n, glob_n; /* local nverts, total nverts */
    std::vector<uintV> nodes;  
    std::vector<uintV> degrees; 
    std::vector<uint64_t> offsets; 
    std::vector<uintV> edges; 

    Graph();
    Graph(MPI_Comm comm);
    void read(const std::string& orig_file);
    void build_csr();
    void print_summary(int print_rank);

};

#endif