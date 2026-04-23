#ifndef REMOVESMALL_H
#define REMOVESMALL_H

#include "distgraph.h"
#include "distauxil.h"
#include "distbft.h"

#include "mxx/samplesort.hpp"
#include "mxx/comm.hpp"
#include "mxx/partition.hpp"  
#include "mxx/shift.hpp"
#include "mxx/distribution.hpp"
// #include "CombBLAS.h" //for scalable sorting

template <typename uintV = uint32_t, typename tuple_type = std::pair<uintV, uintV>>
class RemoveCC {
public:
    Graph<uintV, tuple_type>& G;
    AuxillaryGraph<uintV, tuple_type>& AG;
    DistBFT<uintV, tuple_type>& CC;
    mxx::comm comm;
    std::vector<tuple_type> cc_node;
    std::vector<tuple_type> cc_size;
    std::vector<uintV> small_ccid;
    size_t component_count = 0;
    int rank, size;

    RemoveCC(DistBFT<uintV, tuple_type>& CC)
        : CC(CC), 
          G(CC.G), 
          AG(CC.AG), 
          comm(mxx::comm(MPI_COMM_WORLD)){
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &size);
    }

    static constexpr auto combine_pair = [](const uintV& a, const uintV& b) {
        if constexpr (std::is_same_v<tuple_type, std::pair<uintV, uintV>>) {
        return std::make_pair(a, b);
        } else {
        return std::make_tuple(a, b);
        }
    };
    static constexpr auto segSumOp = [](const tuple_type& x, const tuple_type& y){ 
        tuple_type c;
        std::get<0>(c) = (std::get<1>(y) == 0) ? (std::get<0>(y) + std::get<0>(x)) : std::get<0>(y);
        std::get<1>(c) = std::get<1>(x) || std::get<1>(y); 
        return c;
    };

    void get_cc_size();
    void prefix_first_flag(std::vector<tuple_type>& segscan_vec, uintV trueflag = 1, uintV falseflag = 0);
    void extract_size(std::vector<tuple_type>& segscan_vec);

    void serial_output_cc_result (std::string filename, uintV deg_thresh = 0);
    void output_cc_result(std::string filename, uintV deg_thresh = 0);

    void find_small_components(size_t cc_threshold);
    void remove_small_components(std::string filename, size_t cc_threshold);
};


template <typename uintV, typename tuple_type>
void RemoveCC<uintV, tuple_type>::get_cc_size(){
    /* (v1, v2): v1 is cc_label, v2 is node id */
    cc_node.resize(G.n);
    for(size_t i = 0; i < G.n; i++){
        cc_node[i] = combine_pair(get_a(CC.next_ccid[i]), G.nodes[i]);
    }

	mxx::impl::samplesort(cc_node.begin(), cc_node.end(), [](const tuple_type& x, const tuple_type& y) {
		if (std::get<0>(x) != std::get<0>(y))
		return std::get<0>(x) < std::get<0>(y);
		return std::get<1>(x) < std::get<1>(y);
	}, comm);
    // uint64_t cc_nnz = cc_node.size();
	// std::vector<uint64_t> cc_dist = mxx::allgather(&cc_nnz, 1, comm);
	// combblas::SpParHelper::MemoryEfficientPSort(cc_node.data(), cc_nnz, cc_dist.data(), comm);


    /* get count of v1 (cc_label) in (v1,v2) tuple_type */
	std::vector<tuple_type> segscan_vec(cc_node.size(), tuple_type(1,0));
	prefix_first_flag(segscan_vec);
	mxx::global_scan_inplace(segscan_vec.begin(), segscan_vec.end(), segSumOp, false, comm);
    extract_size(segscan_vec);

    /* get number of components */
    size_t local_count = cc_size.size();
    MPI_Allreduce(&local_count, &component_count, 1, MPI_UNSIGNED_LONG, MPI_SUM, MPI_COMM_WORLD);
}

/* segscan_vec (s1, s2)
	s1 = 1
	s2 = 1 if first occurence, 0 otherwise -- default */
template <typename uintV, typename tuple_type>
void RemoveCC<uintV, tuple_type>::prefix_first_flag(std::vector<tuple_type>& segscan_vec, uintV trueflag, uintV falseflag){
	if(cc_node.empty()) return;

	// last item to next p
	uintV lastcc = std::get<0>(cc_node.back());
	uintV remote_prev = mxx::right_shift(lastcc, comm);
	uintV prev_cc = std::get<0>(cc_node[0]);

	// if first elem == the last one on the prev p
	if (comm.rank() != 0){
		std::get<1>(segscan_vec[0]) = (prev_cc == remote_prev) ? falseflag : trueflag;
	}else{
		std::get<1>(segscan_vec[0]) = trueflag;
	}

	// local segment
	for(size_t i = 1; i < cc_node.size(); i++){
		uintV curr_edge = std::get<0>(cc_node[i]);
		uintV prev_cc = std::get<0>(cc_node[i - 1]);
		std::get<1>(segscan_vec[i]) = (curr_edge != prev_cc) ? trueflag : falseflag;
	}
}

/* extract from segscan results into (ccid, size) pairs */
template <typename uintV, typename tuple_type>
void RemoveCC<uintV, tuple_type>:: extract_size(std::vector<tuple_type>& segscan_vec){
    cc_size.reserve(cc_node.size());
	//segPair is (degree, segment logical)
	// send last item to next processor
	uintV firstcnt = std::get<0>(segscan_vec.front());
	uintV remote_next = mxx::left_shift(firstcnt, comm);

    uintV ccid, cnt;
	for(size_t i = 0; i < cc_node.size()-1; i++){
		if(std::get<0>(segscan_vec[i]) != std::get<0>(segscan_vec[i+1]) - 1){
			ccid = std::get<0>(cc_node[i]);
			cnt = std::get<0>(segscan_vec[i]);
			cc_size.push_back(combine_pair(ccid, cnt));
		}
	}
	if(comm.rank() != comm.size()-1){
		cnt = std::get<0>(segscan_vec.back());
		if (remote_next - 1 != cnt){
			ccid = std::get<0>(cc_node.back());
			cc_size.push_back(combine_pair(ccid, cnt));
		}
	}else{
		if(std::get<0>(segscan_vec.back()) != std::get<0>(segscan_vec.back()) - 1){
			ccid = std::get<0>(cc_node.back());
			cnt = std::get<0>(segscan_vec.back());
			cc_size.push_back(combine_pair(ccid, cnt));
		}
	}

    cc_size.shrink_to_fit();
}

/********** INEFFICIENT! **********/
template <typename uintV, typename tuple_type>
void RemoveCC<uintV, tuple_type>::find_small_components(size_t cc_threshold){
    std::vector<uintV> local_small_ccid;
    local_small_ccid.reserve(cc_size.size());
    for (auto it = cc_size.begin(); it != cc_size.end(); ++it) {
        if (std::get<1>(*it) <= cc_threshold) {
            local_small_ccid.push_back(std::get<0>(*it));
        }
    }
    local_small_ccid.shrink_to_fit();
    // std::cout << "Found " << local_small_ccid.size() << " small components locally." << std::endl;

    small_ccid = mxx::allgatherv(local_small_ccid, comm);
    // if(rank == 0){
    //     std::cout << "Found " << small_ccid.size() << " small components with threshold " << cc_threshold << std::endl;
    //     std::cout << "Small component IDs: ";
    //     for (size_t i = 0; i < small_ccid.size(); ++i) {
    //         std::cout << small_ccid[i];
    //         if (i < small_ccid.size() - 1) std::cout << ", ";
    //     }
    //     std::cout << std::endl;
    // }
}

/********** INEFFICIENT! **********/
template <typename uintV, typename tuple_type>
void RemoveCC<uintV, tuple_type>::remove_small_components(std::string filename, size_t cc_threshold){
    get_cc_size();
    find_small_components(cc_threshold);

    uint64_t local_vertex_count = 0;
    uint64_t local_edge_count = 0;
    std::vector<tuple_type> new_coo;
    new_coo.reserve(G.m);

    std::unordered_set<uintV> small_ccid_set(small_ccid.begin(), small_ccid.end());
    for(size_t i = 0; i < G.n; i++){ 
        uintV c_v = get_a(CC.next_ccid[i]);

        //if not in small_ccid, put in new graph
        if(small_ccid_set.find(c_v) == small_ccid_set.end()) { 
            local_vertex_count++;
            // local_edge_count += G.offsets[i+1] - G.offsets[i];
            for(size_t j = G.offsets[i]; j < G.offsets[i+1]; j++){
                if(std::get<0>(G.coo[j]) <= std::get<1>(G.coo[j])) new_coo.push_back(G.coo[j]); //DIRECT FILE BY NODEID
                local_edge_count++;
            }
        }
        // else{
        //     if(get_a(CC.next_ccid[i]) == 43){
        //     std::cout << "Vertex " << G.nodes[i] << " with CC ID " << c_v << " is in a small component." << std::endl;
        //     }
        // }
    }
    new_coo.shrink_to_fit();


    uint64_t global_vertex_count = mxx::allreduce(local_vertex_count, comm);
    uint64_t global_edge_count = mxx::allreduce(local_edge_count, comm);
    if (rank == 0) std::cout << "New graph has " << global_vertex_count << " vertices and " << global_edge_count << " edges." << std::endl;

    // Parallel print the new graph to file
    std::string graph_filename = "filtered_" + filename;
    MPI_File graph_file;
    MPI_File_open(MPI_COMM_WORLD, graph_filename.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &graph_file);

    std::string local_graph_data;
    for (const auto& edge : new_coo) {
        local_graph_data += std::to_string(std::get<0>(edge)) + " " + std::to_string(std::get<1>(edge)) + "\n";
    }

    size_t local_graph_size = local_graph_data.size();
    size_t graph_offset = 0;

    /* print header */
    if (rank == 0) {
        std::string header = std::to_string(global_vertex_count) + " " + std::to_string(global_vertex_count) + " " + std::to_string(global_edge_count) + "\n";
        MPI_File_write_at(graph_file, 0, header.c_str(), header.size(), MPI_CHAR, MPI_STATUS_IGNORE);
        graph_offset = header.size();
    }

    /* print data */
    MPI_Exscan(&local_graph_size, &graph_offset, 1, MPI_UNSIGNED_LONG, MPI_SUM, MPI_COMM_WORLD);
    std::string header = std::to_string(global_vertex_count) + " " + std::to_string(global_vertex_count) + " " + std::to_string(global_edge_count) + "\n";
    if (rank == 0) {
        graph_offset = header.size();
    } else {
        graph_offset += header.size();
    }

    MPI_File_write_at_all(graph_file, graph_offset, local_graph_data.c_str(), local_graph_size, MPI_CHAR, MPI_STATUS_IGNORE);
    MPI_File_close(&graph_file);
}


#endif //REMOVESMALL_H