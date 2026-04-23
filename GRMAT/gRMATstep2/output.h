#ifndef OUTPUTCC_H
#define OUTPUTCC_H

#include "distgraph.h"
#include "distauxil.h"
#include "distbft.h"

#include "mxx/samplesort.hpp"
#include "mxx/comm.hpp"
#include "mxx/partition.hpp"  
#include "mxx/shift.hpp"
#include "mxx/distribution.hpp"

/* THIS USES MXX SORTING -- DOESNT SCALE BEYOND 1500cores */
template <typename uintV = uint32_t, typename tuple_type = std::pair<uintV, uintV>>
class OutputCC {
public:
    Graph<uintV, tuple_type>& G;
    AuxillaryGraph<uintV, tuple_type>& AG;
    DistBFT<uintV, tuple_type>& CC;
    mxx::comm comm;
    std::vector<tuple_type> cc_node;
    std::vector<tuple_type> cc_size;
    size_t component_count = 0;
    int rank, size;

    OutputCC(DistBFT<uintV, tuple_type>& CC)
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
};


template <typename uintV, typename tuple_type>
void OutputCC<uintV, tuple_type>::get_cc_size(){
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
void OutputCC<uintV, tuple_type>::prefix_first_flag(std::vector<tuple_type>& segscan_vec, uintV trueflag, uintV falseflag){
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
void OutputCC<uintV, tuple_type>:: extract_size(std::vector<tuple_type>& segscan_vec){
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

/* checking mpi io */
// template <typename uintV, typename tuple_type>
// void OutputCC<uintV, tuple_type>:: serial_output_cc_result (std::string filename, uintV deg_thresh){
//     std::vector<tuple_type> all_cc_size = mxx::allgatherv(cc_size, comm);
//     if(all_cc_size.size() != component_count) {
//         std::cout << "Assert failed: all_cc_size.size() = " << all_cc_size.size() 
//                   << ", component_count = " << component_count << std::endl;
//     }
//     assert(all_cc_size.size() == component_count);
    
//     if(rank == 0) std::cout << "allgatherv done" << std::endl;

//     // // Filter out small components
//     // all_cc_size.erase(
//     //     std::remove_if(all_cc_size.begin(), all_cc_size.end(),
//     //         [deg_thresh](const tuple_type& t) {
//     //             return std::get<1>(t) <= deg_thresh;
//     //         }),
//     //     all_cc_size.end()
//     // );

//     // // Sort by size
//     // std::sort(all_cc_size.begin(), all_cc_size.end(), [](const tuple_type& x, const tuple_type& y) {
//     //     if (std::get<1>(x) != std::get<1>(y))
//     //         return std::get<1>(x) > std::get<1>(y);
//     //     return std::get<0>(x) < std::get<0>(y);
//     // });
    
//     if (rank == 0) std::cout << "writing serially, filtered size: " << all_cc_size.size() << std::endl;
//     // Write to file on rank 0
//     if (comm.rank() == 0) {
//         std::ofstream outfile("serial_cc_size_" + filename);
//         if (outfile.is_open()) {
//             for (const auto& tuple : all_cc_size) {
//                 outfile << std::get<0>(tuple) << " " << std::get<1>(tuple) << "\n";
//             }
//             outfile.close();
//             std::cout << "Successfully wrote " << all_cc_size.size() << " components to file" << std::endl;
//         } else {
//             std::cout << "Failed to open output file" << std::endl;
//         }
//     }
// }

template <typename uintV, typename tuple_type>
void OutputCC<uintV, tuple_type>:: output_cc_result(std::string filename, uintV deg_thresh){
    get_cc_size();

    /* testing if all nodes are accounted for */
    size_t local_sum = 0;
    for (const auto& tuple : cc_size) {
        local_sum += std::get<1>(tuple);
    }
    size_t global_sum = mxx::allreduce(local_sum, [](const size_t& a, const size_t& b) { return a + b; }, comm);
    if (global_sum != G.glob_n) {
        std::cout << "Assert failed: global_sum = " << global_sum 
                  << ", glob_n = " << G.glob_n << std::endl;
    }
    assert(global_sum == G.glob_n);
    /******************************************/

    /* remove small components */
    cc_size.erase(
        std::remove_if(cc_size.begin(), cc_size.end(),
            [deg_thresh](const tuple_type& t) {
                return std::get<1>(t) <= deg_thresh;
            }),
        cc_size.end()
    );

    /* sort by size (std::get<1>)*/
    mxx::impl::samplesort(cc_size.begin(), cc_size.end(), [](const tuple_type& x, const tuple_type& y) {
		if (std::get<1>(x) != std::get<1>(y))
		return std::get<1>(x) > std::get<1>(y);
		return std::get<0>(x) < std::get<0>(y);
	}, comm);


    std::string local_data;
    for (const auto& tuple : cc_size) {
        local_data += std::to_string(std::get<0>(tuple)) + " " + std::to_string(std::get<1>(tuple)) + "\n";
    }

    /* outputs */
    MPI_File file;
    std::string stem = filename;
    auto dot = stem.find_last_of('.');
    if (dot != std::string::npos) stem = stem.substr(0, dot);
    std::string full_filename = "cc_size_" + stem + ".txt";
    MPI_File_open(MPI_COMM_WORLD, full_filename.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &file);

    size_t local_size = local_data.size();
    size_t offset = 0;
    
    // Write component_count as first entry on rank 0
    if (rank == 0) {
        std::string header = std::to_string(component_count) + "\n";
        MPI_File_write_at(file, 0, header.c_str(), header.size(), MPI_CHAR, MPI_STATUS_IGNORE);
        offset = header.size();
    }
    
    // Calculate offset for each rank's data
    MPI_Exscan(&local_size, &offset, 1, MPI_UNSIGNED_LONG, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0) {
        std::string header = std::to_string(component_count) + "\n";
        offset += header.size();
    } else {
        size_t header_size = std::to_string(component_count).size() + 1;
        offset += header_size;
    }

    MPI_File_write_at_all(file, offset, local_data.c_str(), local_size, MPI_CHAR, MPI_STATUS_IGNORE);
    MPI_File_close(&file);

}


#endif //OUTPUTCC_H