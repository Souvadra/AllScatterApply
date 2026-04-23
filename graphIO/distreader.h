#ifndef DISTREADER_H
#define DISTREADER_H

#include "common.h"
#include <iostream> 
#include <algorithm> 
#include <cassert>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <tuple>
#include <iomanip>
#include <limits>

#include <mpi.h>

#include "mxx/samplesort.hpp"
#include "mxx/comm.hpp"
#include "mxx/partition.hpp"  
#include "mxx/shift.hpp"
#include "mxx/distribution.hpp"
#include "suffixsum.h"

#define READCHUNK 2048 // Bytes

template <typename uintV, typename tuple_type> class Graph;

template <typename uintV = uint32_t, typename tuple_type = std::pair<uintV, uintV>>
class DistributedReader {
    template<typename U, typename T> friend class Graph;
    
public:
    distribute_t dist;
    std::vector<tuple_type>& edgelist;
    std::vector<uintV>& vertices; //!! not initialized in BLOCKEDGE
    // std::vector<uintV>& start_vertices;
    size_t& local_n, & glob_n; //!! not initialized in BLOCKEDGE
    size_t& local_m, & glob_m; 
    int rank, size;
    mxx::comm comm;

    DistributedReader(Graph<uintV, tuple_type>& G, distribute_t dist = BLOCKEDGE);
    void MPI_Read(const std::string& filename);

	/* parallel io */
    void get_dimensions(size_t &rows, size_t &cols, size_t &nnz, MPI_Offset &data_offset, const char* filename);
    void read_and_put(char* filename, MPI_Offset data_offset);
    void process_edge_list();
    void read_graph_from_file(const std::string& filename);
    
    void shuffle_edgelist();


    /* scan operators */
    static constexpr auto segSumOp = [](const tuple_type& x, const tuple_type& y){ 
        tuple_type c;
        std::get<0>(c) = (std::get<1>(y) == 0) ? (std::get<0>(y) + std::get<0>(x)) : std::get<0>(y);
        std::get<1>(c) = std::get<1>(x) || std::get<1>(y); 
        return c;
    };

    /* reversed in the implementation -- write operator the same way you'd write for prefix sum*/
    static constexpr auto suffixMaxOp = [](const tuple_type& x, const tuple_type& y) {
        tuple_type c;
        std::get<0>(c) = (std::get<1>(y) == 0) ? std::max(std::get<0>(x), std::get<0>(y)) : std::get<0>(y);
        std::get<1>(c) = std::get<1>(x) || std::get<1>(y); 
        return c;
    };

    static constexpr auto sumTupleFirst = [](const tuple_type& x, const tuple_type& y) {
        tuple_type c;
        std::get<0>(c) = std::get<0>(y) + std::get<0>(x);
        std::get<1>(c) = std::get<1>(y); 
        return c;
    };

	/* utils / debugs */
    void print_stuff();
    void print_stuff(const std::string& stage);


    /*************************************/
    int owner_pe(uintV query) {
        /* example of a randomly chosen 64-bit seed */
        uint64_t qry = static_cast<uint64_t>(query);
        const uint64_t seed = GLOBALSEED;
        return MurmurHash64A(qry, seed) % size;
    }

};

#endif