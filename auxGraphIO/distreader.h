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
#define PE(node_id) (std::distance(start_vertices.begin(), std::upper_bound(start_vertices.begin(), start_vertices.end(), node_id)) - 1)

#define READCHUNK 2048 // Bytes

template <typename uintV, typename tuple_type> class Graph;

template <typename uintV = uint32_t, typename tuple_type = std::pair<uintV, uintV>>
class DistributedReader {
    template<typename U, typename T> friend class Graph;
    
public:
    distribute_t dist;
    std::vector<tuple_type>& edgelist;
    std::vector<uintV>& vertices; //!! not initialized in BLOCKEDGE
    std::vector<uintV>& start_vertices;
    size_t& local_n, & glob_n; //!! not initialized in BLOCKEDGE
    size_t& local_m, & glob_m; 
    int rank, size;
    mxx::comm comm;

    MPI_Offset data_offset; 
    DistributedReader(Graph<uintV, tuple_type>& G, distribute_t dist = BLOCKEDGE);
    void MPI_Read(const std::string& filename);

	/* parallel io */
    void get_dimensions(size_t &rows, size_t &cols, size_t &nnz, const char* filename);
    void read_and_put(char* filename);
    void process_edge_list();
    void read_graph_from_file(const std::string& filename);
    void shuffle_edgelist(size_t startvtxID, size_t endvtxID);

    // void get_dimensions(size_t &rows, size_t &cols, size_t &nnz, MPI_Offset &data_offset, const char* filename);
    // void read_and_put(char* filename, MPI_Offset data_offset);
    // void process_edge_list();
    // void read_graph_from_file(const std::string& filename);
    // void shuffle_edgelist();
    
	/* symmetricize -- now inside process_edge_list */
    // void make_graph_undirected();

	/* distribute graph by edges*/
    void distribute_graph_by_edge();
    void prefix_first_flag(std::vector<tuple_type>& segscan_vec, uintV trueflag = 1, uintV falseflag = 0);
    void suffix_first_flag(std::vector<tuple_type>& segscan_vec);
    void keep_prefix_first_only(std::vector<tuple_type>& segscan_vec);
    void redistribute_edges(std::vector<tuple_type>& segscan_vec);

    /* set graph data -- used in distributing by edges */
    void get_total_edges();
    void get_nodeid_splits();
    void print_summary();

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
    void test_degree(std::vector<tuple_type>& segscan_vec, std::vector<tuple_type>& degree_pair);


    /*************************************/
    /* new shuffle - relabel */
    void degree_based_partitioning(std::vector<tuple_type> &old2newID);
    static void sort_pairs_H2LF(std::vector<tuple_type> &vec);
    static void sort_pairs_L2HF(std::vector<tuple_type> &vec);
    static void sort_pairs_H2LS(std::vector<tuple_type> &vec);
    static void sort_pairs_L2HS(std::vector<tuple_type> &vec);
    void compute_degree(std::vector<tuple_type> &deg);
    void compute_degree_histogram(std::vector<tuple_type> &deg, std::vector<tuple_type> &deghist);
    void print_load_imbalance();
    void compare_degree_distribution(std::vector<tuple_type> &before, std::vector<tuple_type> &after);
    void repartition_graph(std::vector<tuple_type> &senddeg, std::vector<tuple_type> &old2newID);
    tuple_type key_val_pair_bsearch(std::vector<tuple_type> &vec, uintV key);
    void equally_redistribute(std::vector<tuple_type> &oldv, std::vector<tuple_type> &newv);
    void shuffle_coo(std::vector<tuple_type> &sdeg, std::vector<tuple_type> &rdeg);
    void get_send_pe_from_recv_deg(std::vector<tuple_type> &sendpe, std::vector<tuple_type> &recvdeg);
    void send_right(std::vector<tuple_type> &data);
    uintV change_v_item(uintV oldquery, const std::vector<tuple_type> &idmap, int8_t* sign_ptr);
    void relabel_graph( std::vector<tuple_type> &idmap);
    void update_communicator();
    
    int owner_pe(uintV query) {
        /* example of a randomly chosen 64-bit seed */
        uint64_t qry = static_cast<uint64_t>(query);
        const uint64_t seed = GLOBALSEED;
        return MurmurHash64A(qry, seed) % size;
    }


    void print_first_last_10_edges(const std::string& stage) {
        size_t n = edgelist.size();
        std::cout << stage << " Rank " << rank << " - edgelist size: " << n << std::endl;
        std::cout << stage << " First 10 edges:" << std::endl;
        for (size_t i = 0; i < std::min(size_t(10), n); ++i) {
            std::cout << stage << " (" << std::get<0>(edgelist[i]) << ", " << std::get<1>(edgelist[i]) << ") ";
        }
        std::cout << std::endl;
        std::cout << stage << " Last 10 edges:" << std::endl;
        if (n > 0) {
            size_t start = n > 10 ? n - 10 : 0;
            for (size_t i = start; i < n; ++i) {
                std::cout << stage << " (" << std::get<0>(edgelist[i]) << ", " << std::get<1>(edgelist[i]) << ") ";
            }
            std::cout << std::endl;
        }
    }

};

#endif