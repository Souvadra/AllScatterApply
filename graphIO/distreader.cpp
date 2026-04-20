#include "distreader.h"
#include "distgraph.h"
#include <type_traits>

#define TESTEDGEDIST 0
#define INPUTVERBOSE 0
template <typename uintV, typename tuple_type>
DistributedReader<uintV, tuple_type>::DistributedReader(Graph<uintV, tuple_type>& G, distribute_t dist)
    : dist(dist),
      edgelist(G.coo),
      vertices(G.nodes), //!! not initialized in BLOCKEDGE
    //   start_vertices(G.nodeid_splits),
      glob_n(G.glob_n), //!! not initialized in BLOCKEDGE
      glob_m(G.glob_m),
      local_n(G.n), //!! not initialized in BLOCKEDGE
      local_m(G.m),
      comm(mxx::comm(MPI_COMM_WORLD)) {

    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::MPI_Read(const std::string& filename) {
	int rank, nprocs;
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

	read_graph_from_file(filename);

	#if INPUTVERBOSE
		print_stuff("after distribution");
	#endif
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::get_dimensions(size_t &rows, size_t &cols, size_t &nnz, MPI_Offset &data_offset, const char* filename) {
	MPI_File file;

	MPI_File_open(MPI_COMM_WORLD, filename, MPI_MODE_RDONLY, MPI_INFO_NULL, &file);

	rows = cols = nnz = 0;
	if (rank == 0) {
		/* only accept a line as dim if it parses 3 integers. */
		const int HEADER_BUF_SIZE = 4096;
		char buf[HEADER_BUF_SIZE] = {};
		MPI_File_read_at(file, 0, buf, HEADER_BUF_SIZE, MPI_CHAR, MPI_STATUS_IGNORE);

		MPI_Offset pos = 0;
		while (pos < HEADER_BUF_SIZE) {
			MPI_Offset line_start = pos;
			/* advance pos to just past the '\n', track line_end before it */
			while (pos < HEADER_BUF_SIZE && buf[pos] != '\n') pos++;
			MPI_Offset line_end = pos; /* points at '\n' or HEADER_BUF_SIZE */
			if (pos < HEADER_BUF_SIZE) pos++; /* consume '\n' */

			/* strip trailing '\r' for \r\n files */
			if (line_end > line_start && buf[line_end - 1] == '\r') line_end--;

			if (buf[line_start] == '%') continue;

			if (line_end <= line_start) continue; /* skip blank lines */

			/* try to parse this line as "rows cols nnz" */
			std::string dim_line(buf + line_start, line_end - line_start);
			std::istringstream iss(dim_line);
			size_t r = 0, c = 0, n = 0;
			if ((iss >> r >> c >> n) && r > 0 && c > 0) {
				rows = r; cols = c; nnz = n;
				data_offset = pos; /* byte offset where actual data begins */
				break;
			}
		}
	}

	MPI_Bcast(&rows, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
	MPI_Bcast(&cols, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
	MPI_Bcast(&nnz, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
	MPI_Bcast(&data_offset, 1, MPI_LONG_LONG_INT, 0, MPI_COMM_WORLD);

	MPI_File_close(&file);

	if ((rows != cols) && (rank == 0)) {
		std::cerr << "Not a graph" << std::endl;
		std::cerr << "Rows: " << rows << ", Cols: " << cols << ", NNZ: " << nnz << std::endl;
		std::cerr << "Exiting..." << std::endl;
		exit(-1);
	}
	#if INPUTVERBOSE
		if (rank == 0) std::cout << "Rank: " << rank << " Rows: " << rows << ", Cols: " << cols << ", NNZ: " << nnz << std::endl;
		if (rank == 0) std::cout << "Data offset: " << data_offset << std::endl;
	#endif
}


template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::read_and_put(char* filename, MPI_Offset data_offset) {
	/* get the overall size of the file */
	MPI_File file;
	MPI_File_open(MPI_COMM_WORLD, filename, MPI_MODE_RDONLY, MPI_INFO_NULL, &file);
	MPI_Offset filesize;
	MPI_File_get_size(file, &filesize);

	int64_t data_size = filesize - data_offset;
	int64_t block_size = data_size / size;
	int64_t start_idx = data_offset + rank * block_size;
	int64_t end_idx = (rank == size - 1) ? filesize : start_idx + block_size;
	if (rank < size - 1) {
		end_idx += READCHUNK; /* read extra and (hopefully not) regret later */
	}
	block_size = end_idx - start_idx;

	edgelist.reserve(block_size);

	char* buffer = new char[block_size + 1]; // +1 for null terminator
    MPI_File_read_at(file, start_idx, buffer, block_size, MPI_CHAR, MPI_STATUS_IGNORE);
    buffer[block_size] = '\0'; // Ensure null-termination
    MPI_File_close(&file);

    std::istringstream input_stream{std::string(buffer, block_size)};
    delete[] buffer; 

	std::string line;

    /* remove the all info after the last `\n` character to remove half read data */
    std::string buffer_str = input_stream.str();
    size_t last_idx = buffer_str.length() - 1;
    while (last_idx > 0) {
        if (buffer_str[last_idx] == '\n') {
            input_stream.str(buffer_str.substr(0, last_idx + 1));
            break;
        }
        last_idx--;
    }

	/* other ranks start mid-file, skip partial lines at the beginning */
	if (rank != 0) {
		std::getline(input_stream, line);
	}

	while (std::getline(input_stream, line)) {
		std::istringstream line_stream(line);
		uintV u, v;
		if (line_stream >> u >> v) {
		edgelist.emplace_back(u, v); // store edges with zero-based indexing
		}
	}
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::shuffle_edgelist() {

	std::vector<std::vector<tuple_type>> sbuf_per_pe;
	sbuf_per_pe.resize(size);

	std::vector<tuple_type> sbuf;
	std::vector<tuple_type> rbuf;
  
	/* assign each edge inside it's correct destination processor sendbuffer */
	for (auto edge : edgelist) {
		int dst_pe = owner_pe(edge.first);
		sbuf_per_pe[dst_pe].push_back(edge);
	}

	/* initialize and fill sendcount array */
	std::vector<size_t> scount(size, 0);

  size_t sbufsizeneeded = 0;
  for (size_t i = 0; i < size; i++) {
    scount[i] = sbuf_per_pe[i].size();
    sbufsizeneeded += sbuf_per_pe[i].size();
  }

	/* fill the final sendbuffer array */
  sbuf.reserve(sbufsizeneeded);
  for (size_t i = 0; i < size; i++) {
		std::sort(sbuf_per_pe[i].begin(), sbuf_per_pe[i].end(),
			[](const tuple_type &a, const tuple_type &b) {
				if (std::get<0>(a) != std::get<0>(b))
					return std::get<0>(a) < std::get<0>(b);
				return std::get<1>(a) < std::get<1>(b);
			});

    for (size_t j = 0; j < sbuf_per_pe[i].size(); j++) {
      sbuf.push_back(sbuf_per_pe[i][j]);
    }
    sbuf_per_pe[i].clear();
		sbuf_per_pe[i].shrink_to_fit();
  }

	/* perform the manytomany operation now */
	edgelist = mxx::all2allv(sbuf, scount, comm);
	local_m = edgelist.size();
}


template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::process_edge_list() {
	/* Get unique number of nodes in the whole graph */
	uintV minnodeID = INT32_MAX; 
	uintV maxnodeID = 0;

	/* make sure all elements are <small, large> looking tuple */
	for (auto& edge : edgelist) {
		uintV one = std::get<0>(edge);
		uintV two = std::get<1>(edge);

		uintV mn = std::min(one, two);
		uintV mx = std::max(one, two);

		std::get<0>(edge) = mn;
		std::get<1>(edge) = mx;

		minnodeID = std::min(mn, minnodeID);
		maxnodeID = std::max(mx, maxnodeID);
	}

	/* remove self-loop */
	edgelist.erase(std::remove_if(edgelist.begin(), edgelist.end(),
		[](const tuple_type& edge) {return std::get<0>(edge) == std::get<1>(edge);}), 
		edgelist.end()
	);

	/* NEW: make graph undirected here -- so we only sort once */
	std::vector<tuple_type> tmp;
	for (const auto& edge : edgelist) {
		uintV u = std::get<0>(edge);
		uintV v = std::get<1>(edge);
		tmp.emplace_back(v, u);
	}
	edgelist.insert(edgelist.end(), tmp.begin(), tmp.end());

	/* NEW Souvi : Each processor decides on it's start and end vertex that it owns */
	uintV globalminID = mxx::allreduce(minnodeID, mxx::min<uintV>(), comm);
	uintV globalmaxID = mxx::allreduce(maxnodeID, mxx::max<uintV>(), comm);
	this->glob_n = static_cast<size_t>(globalmaxID - globalminID + 1);

	/* Sanity: Edges before splitting */
	// size_t ledges = edgelist.size();
	// size_t gedges; // = mxx::allreduce(ledges, mxx::sum<size_t>(), comm);
	// MPI_Allreduce(&ledges, &gedges, 1, MPI_UINT64_T, MPI_SUM, comm);
	// if (rank == 0) std::cout << "Before edges: " << gedges << std::endl;

	/* perform the shuffle operation */
	shuffle_edgelist();

	/* Sanity: Edges after splitting */
	// ledges = edgelist.size();
	// MPI_Allreduce(&ledges, &gedges, 1, MPI_UINT64_T, MPI_SUM, comm);
	// if (rank == 0) std::cout << "After edges: " << gedges << std::endl;

	/* cleanup duplicate edges from the edgelist */
	std::sort(edgelist.begin(), edgelist.end(),
		[](const tuple_type &a, const tuple_type &b) {
		if (std::get<0>(a) != std::get<0>(b)) return std::get<0>(a) < std::get<0>(b);
		return std::get<1>(a) < std::get<1>(b);
	});	

	// Remove duplicates from edgelist in-place
	auto last = std::unique(edgelist.begin(), edgelist.end(),
		[](const tuple_type& a, const tuple_type& b) {
			return a == b;
		});
	edgelist.erase(last, edgelist.end());
	edgelist.shrink_to_fit();

	print_stuff("Right after process edge list");

	/* SANITY */
	for (auto &edge : edgelist) {
		uintV u = std::get<0>(edge);
	}

	size_t local_e_size = edgelist.size();
	MPI_Allreduce(&local_e_size, &this->glob_m, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);

	this->local_m = edgelist.size();
	
	size_t localV = 1;
	uintV lastu = edgelist[0].first;
	for (auto &p : edgelist) {
		if (p.first != lastu) {
			localV++;
			lastu = p.first;
		}
	}

	this->local_n = localV;
}


template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::read_graph_from_file(const std::string& filename) {
	size_t rows, cols, nnz;
	MPI_Offset data_offset = 0;
	char* filename_char = const_cast<char*>(filename.c_str());

	/* get the matrix size and the byte offset where actual data begins */
	get_dimensions(rows, cols, nnz, data_offset, filename_char);

	/* now read the edge lists (read a bit extra and remove later) */
	read_and_put(filename_char, data_offset);

	/* process edge lists - remove duplicates and self loops */
	process_edge_list();
}


template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::print_stuff() {
    MPI_Barrier(MPI_COMM_WORLD);
	uint64_t local_size = edgelist.size();
	uint64_t global_size = 0;
	mxx::datatype mpi_uint64t = mxx::get_datatype<uint64_t>();

	MPI_Allreduce(&local_size, &global_size, 1, mpi_uint64t.type(), MPI_SUM, MPI_COMM_WORLD);
	if (rank == 0) {
        std::cout << "Total edges after processing: " << global_size << std::endl;
    }
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::print_stuff(const std::string& stage) {
	MPI_Barrier(MPI_COMM_WORLD);
	unsigned long long local_size = edgelist.size();
	unsigned long long global_size = 0;
	MPI_Allreduce(&local_size, &global_size, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
	if (rank == 0) {
		std::cout << "Total edges " << stage << ": " << global_size << std::endl;
	}
}

// /* block distribute by vertices */
// // void block_distribute_graph_by_vertex_id(std::vector<uintV> &vertices, std::vector<tuple_type> &edgelist) {
// // void block_distribute_graph_by_vertex_id(std::vector<uintV> &vertices, std::vector<tuple_type> &edgelist) {


// /* evenly distributed edges, without vertices crossing processors */
// /* NOTE!!: currently suffix scan is O(m). Can be O(n + p) but shouldn't matter. */
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::distribute_graph_by_edge(){
// 	#if INPUTVERBOSE
// 		if(rank == 0) std::cout << "distributing graph by edge" << std::endl;
// 	#endif 

// 	/* get degree of vertices v1 in (v1,v2) tuple_type in each processor */
// 	std::vector<tuple_type> segscan_vec(edgelist.size(), tuple_type(1,0));
// 	prefix_first_flag(segscan_vec);
// 	mxx::global_scan_inplace(segscan_vec.begin(), segscan_vec.end(), segSumOp, false, comm);

// 	#if TESTEDGEDIST
// 		std::vector<tuple_type> degree_pair;
// 		test_degree(segscan_vec, degree_pair);
// 	#endif 

// 	suffix_first_flag(segscan_vec);
// 	#if 0
// 		/******* printing stuff ******/
// 		if (rank == 1){
// 			std::cout << "\nFirst 20 pairs in segscan_vec:" << std::endl;
// 			for (size_t i = 200; i < std::min(static_cast<size_t>(250), segscan_vec.size()); i++) {
// 				std::cout << "(" << std::get<0>(segscan_vec[i]) << ", " << std::get<1>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;

// 			std::cout << "\nLast 20 pairs in segscan_vec:" << std::endl;
// 			size_t start_idx = segscan_vec.size() > 20 ? segscan_vec.size() - 20 : 0;
// 			for (size_t i = start_idx; i < segscan_vec.size(); i++) {
// 				std::cout << "(" << std::get<0>(segscan_vec[i]) << ", " << std::get<1>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;
// 		}
// 	#endif
// 	mxx::global_suffix_scan_inplace(segscan_vec.begin(), segscan_vec.end(), suffixMaxOp, false, comm);
// 	#if TESTEDGEDIST
// 		/* actual answers */
// 		std::vector<tuple_type> all_degree_pairs = mxx::gatherv(degree_pair, 0, comm);

// 		/* get current answers to test against all_degree_pairs*/
// 		std::vector<tuple_type> scan_pairs;
// 		for (size_t i = 0; i < edgelist.size(); i++) {
// 			scan_pairs.emplace_back(std::get<0>(edgelist[i]), std::get<0>(segscan_vec[i]));
// 		}
// 		// std::sort(scan_pairs.begin(), scan_pairs.end()); //guaranteed to be sorted
// 		scan_pairs.erase(std::unique(scan_pairs.begin(), scan_pairs.end()), scan_pairs.end());
// 		std::vector<tuple_type> all_scan_degree_pairs = mxx::gatherv(scan_pairs, 0, comm);
		
// 		if (rank == 0) {
// 			all_scan_degree_pairs.erase(std::unique(all_scan_degree_pairs.begin(), all_scan_degree_pairs.end()), all_scan_degree_pairs.end());
// 			// std::sort(all_scan_degree_pairs.begin(), all_scan_degree_pairs.end());
// 			// std::sort(all_degree_pairs.begin(), all_degree_pairs.end());
			
// 			if (all_scan_degree_pairs.size() != all_degree_pairs.size()) {
// 				std::cout << "Size mismatch: all_scan_degree_pairs.size() = " << all_scan_degree_pairs.size() 
// 						<< ", all_degree_pairs.size() = " << all_degree_pairs.size() << std::endl;

// 				std::set<tuple_type> scan_set(all_scan_degree_pairs.begin(), all_scan_degree_pairs.end());
// 				std::set<tuple_type> degree_set(all_degree_pairs.begin(), all_degree_pairs.end());
				
// 				// Find elements in scan_set but not in degree_set
// 				std::vector<tuple_type> scan_only;
// 				std::set_difference(scan_set.begin(), scan_set.end(), 
// 								degree_set.begin(), degree_set.end(), 
// 								std::back_inserter(scan_only));
				
// 				// Find elements in degree_set but not in scan_set
// 				std::vector<tuple_type> degree_only;
// 				std::set_difference(degree_set.begin(), degree_set.end(), 
// 								scan_set.begin(), scan_set.end(), 
// 								std::back_inserter(degree_only));
				
// 				if (!scan_only.empty() || !degree_only.empty()) {
// 					std::cout << "Mismatch found!" << std::endl;
// 					if (!scan_only.empty()) {
// 						std::cout << scan_only.size() << " Elements only in scan_pairs: ";
// 						for (const auto& elem : scan_only) {
// 							std::cout << "(" << std::get<0>(elem) << ", " << std::get<1>(elem) << ") ";
// 						}
// 						std::cout << std::endl;
// 					}
// 					if (!degree_only.empty()) {
// 						std::cout << "Elements only in degree_pairs: ";
// 						for (const auto& elem : degree_only) {
// 							std::cout << "(" << std::get<0>(elem) << ", " << std::get<1>(elem) << ") ";
// 						}
// 						std::cout << std::endl;
// 					}
// 				}
// 			} else {
// 				bool are_equal = true;
// 				int mismatch_count = 0;
// 				for (size_t i = 0; i < all_scan_degree_pairs.size(); i++) {
// 					if (!(std::get<0>(all_scan_degree_pairs[i]) == std::get<0>(all_degree_pairs[i]) && 
// 						std::get<1>(all_scan_degree_pairs[i]) == std::get<1>(all_degree_pairs[i]))) {
// 						are_equal = false;
// 						mismatch_count++;
// 					}
// 				}
// 				if (are_equal) {
// 					std::cout << "All degree match!" << std::endl;
// 				} else {
// 					std::cout << "Degree mismatch count: " << mismatch_count << std::endl;
// 					assert(false);
// 				}
// 			}
// 		}
// 	#endif 
// 	#if 0
// 		/* printing stuff */
// 		if (rank == 1) {
// 			// std::cout << "First 10 degree pairs: ";
// 			// for (size_t i = 439; i < std::min(static_cast<size_t>(500), all_degree_pairs.size()); i++) {
// 			// 	std::cout << "(" << std::get<0>(all_degree_pairs[i]) << "," << std::get<1>(all_degree_pairs[i]) << ") ";
// 			// }
// 			// std::cout << std::endl;
			
// 			std::cout << "\nFirst 20 pairs in segscan degree:" << std::endl;
// 			for (size_t i = 200; i < std::min(static_cast<size_t>(250), segscan_vec.size()); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<0>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;

// 			std::cout << "\nLast 20 pairs in segscan degree:" << std::endl;
// 			size_t start_idx = segscan_vec.size() > 20 ? segscan_vec.size() - 20 : 0;
// 			for (size_t i = start_idx; i < segscan_vec.size(); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<0>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;
// 			std::cout << "\nFirst 20 pairs in segscan_vec:" << std::endl;
// 			for (size_t i = 0; i < std::min(static_cast<size_t>(20), segscan_vec.size()); i++) {
// 				std::cout << "(" << std::get<0>(segscan_vec[i]) << ", " << std::get<1>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;

// 			std::cout << "\nFirst 20 pairs in edgelist:" << std::endl;
// 			for (size_t i = 0; i < std::min(static_cast<size_t>(20), edgelist.size()); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<1>(edgelist[i]) << ") ";
// 			}
// 			std::cout << std::endl;
// 		}
// 	#endif 

// 	/* get inclusive offset */
// 	keep_prefix_first_only(segscan_vec);
// 	#if 0
// 		if(rank == 1){
// 			std::cout << "\n200-250 pairs in segscan_vec after keep_prefix_first:" << std::endl;
// 			for (size_t i = 200; i < std::min(static_cast<size_t>(250), segscan_vec.size()); i++) {
// 				std::cout << "(" << std::get<0>(segscan_vec[i]) << ", " << std::get<1>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;

// 		}
// 	#endif 
// 	mxx::global_scan_inplace(segscan_vec.begin(), segscan_vec.end(), sumTupleFirst, false, comm);

// 	#if 0
// 		/* print stuff */
// 		if(rank == 1){
// 			std::cout << "\nFirst 20 pairs of (edgelist[i], segscan_vec[i]):" << std::endl;
// 			for (size_t i = 200; i < std::min(static_cast<size_t>(250), edgelist.size()); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<0>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;
			
// 			std::cout << "\nLast 20 pairs of (edgelist[i], segscan_vec[i]):" << std::endl;
// 			size_t start_idx = edgelist.size() > 20 ? edgelist.size() - 20 : 0;
// 			for (size_t i = start_idx; i < edgelist.size(); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<0>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;
// 		}
// 	#endif 

	
// 	get_total_edges();
// 	#if 0
// 		MPI_Barrier(MPI_COMM_WORLD);

// 		/* print stuff */
// 		if(rank == 1 || rank == 2){
// 			std::cout << "\nbefore assign: First 20 pairs of (edgelist[i], segscan_vec[i]):" << std::endl;
// 			for (size_t i = 0; i < std::min(static_cast<size_t>(250), edgelist.size()); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<0>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;
			
// 			std::cout << "\nbefore assign: Last 20 pairs of (edgelist[i], segscan_vec[i]):" << std::endl;
// 			size_t start_idx = edgelist.size() > 60 ? edgelist.size() - 60 : 0;
// 			for (size_t i = start_idx; i < edgelist.size(); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<0>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;
// 		}
// 		MPI_Barrier(MPI_COMM_WORLD);
// 	#endif 
// 	/* get target proc */
// 		/* - local division
// 		   - decrement the first vertex occurence if nproc divides no. of edges
// 			divide & mod. if mod is 0, = div - 1, otherwise if mod is > 0, = div.
// 		*/
// 	size_t chunksize;
// 	// if global mod is 0, subtract 1 on first occurence. if global mod is 1, do nothing. 
// 	if(glob_m % size != 0){
// 		chunksize = glob_m / size + 1;
// 		for(auto& s : segscan_vec) std::get<0>(s) /= chunksize;
// 	}else{
// 		chunksize = glob_m / size;
// 		for(auto& s : segscan_vec){
// 			uintV div = std::get<0>(s) / chunksize;
// 			uintV mod = std::get<0>(s) % chunksize;
// 			std::get<0>(s) = (mod == 0)? (div - 1) : div;
// 		}
// 	}

// 	#if 0
// 		/* print stuff */
// 		if(rank == 0){
// 			std::cout << "glob_m is " << this->glob_m << std::endl;
// 			std::cout << "glob_m / p chunksize is " << chunksize << std::endl;
// 		}


// 		if(rank == 1 || rank == 2){
// 			std::cout << "glob_m is " << this->glob_m << std::endl;

// 			std::cout << "\nFirst 20 pairs of (edgelist[i], segscan_vec[i]):" << std::endl;
// 			for (size_t i = 0; i < std::min(static_cast<size_t>(250), edgelist.size()); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<0>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;
			
// 			std::cout << "\nLast 20 pairs of (edgelist[i], segscan_vec[i]):" << std::endl;
// 			size_t start_idx = edgelist.size() > 60 ? edgelist.size() - 60 : 0;
// 			for (size_t i = start_idx; i < edgelist.size(); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<0>(segscan_vec[i]) << ") ";
// 			}
// 			std::cout << std::endl;

// 			std::cout << "\nFirst 20 pairs of edgelist[i]:" << std::endl;
// 			for (size_t i = 0; i < std::min(static_cast<size_t>(250), edgelist.size()); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<1>(edgelist[i]) << ") ";
// 			}
// 			std::cout << std::endl;
			
// 			std::cout << "\nLast 20 pairs of edgelist[i]:" << std::endl;
// 			start_idx = edgelist.size() > 60 ? edgelist.size() - 60 : 0;
// 			for (size_t i = start_idx; i < edgelist.size(); i++) {
// 				std::cout << "(" << std::get<0>(edgelist[i]) << ", " << std::get<1>(edgelist[i]) << ") ";
// 			}
// 			std::cout << std::endl;

// 		}
// 	#endif 

// 	#if TESTEDGEDIST
// 		for(size_t i = 0; i < segscan_vec.size(); i++){
// 			if (!(std::get<0>(segscan_vec[i]) < size)) {
// 				std::cout << "Assertion failed at rank " << rank << ", index " << i 
// 						<< ": edgelist[" << i << "] = " << std::get<0>(edgelist[i])
// 						<< ", segscan_vec[" << i << "] = " << std::get<0>(segscan_vec[i])
// 						<< ", size = " << size << std::endl;
// 			}
// 			assert(std::get<0>(segscan_vec[i]) < size);
// 		}
// 	#endif
// 	redistribute_edges(segscan_vec);
// 	get_nodeid_splits();
// }


// /* segscan_vec (s1, s2)
// 	s1 = 1
// 	s2 = 1 if first occurence, 0 otherwise -- default */
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::prefix_first_flag(std::vector<tuple_type>& segscan_vec, uintV trueflag, uintV falseflag){
// 	if(edgelist.empty()) return;

// 	// last item to next p
// 	uintV lastnode = std::get<0>(edgelist.back());
// 	uintV remote_prev = mxx::right_shift(lastnode, comm);
// 	uintV prev_edge = std::get<0>(edgelist[0]);

// 	// if first elem == the last one on the prev p
// 	if (comm.rank() != 0){
// 		std::get<1>(segscan_vec[0]) = (prev_edge == remote_prev) ? falseflag : trueflag;
// 	}else{
// 		std::get<1>(segscan_vec[0]) = trueflag;
// 	}

// 	// local segment
// 	for(size_t i = 1; i < edgelist.size(); i++){
// 		uintV curr_edge = std::get<0>(edgelist[i]);
// 		uintV prev_edge = std::get<0>(edgelist[i - 1]);
// 		std::get<1>(segscan_vec[i]) = (curr_edge != prev_edge) ? trueflag : falseflag;
// 	}
// }


// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::keep_prefix_first_only(std::vector<tuple_type>& segscan_vec){
// 	if(edgelist.empty()) return;

// 	// last item to next p
// 	uintV lastnode = std::get<0>(edgelist.back());
// 	uintV remote_prev = mxx::right_shift(lastnode, comm);
// 	uintV prev_edge = std::get<0>(edgelist[0]);

// 	// if first elem == the last one on the prev p
// 	if (comm.rank() != 0){
// 		std::get<1>(segscan_vec[0]) = (prev_edge == remote_prev) ? 0 : 1;
// 	}else{
// 		std::get<1>(segscan_vec[0]) = 1;
// 	}
// 	std::get<0>(segscan_vec[0]) *= std::get<1>(segscan_vec[0]);

// 	// local segment
// 	for(size_t i = 1; i < edgelist.size(); i++){
// 		uintV curr_edge = std::get<0>(edgelist[i]);
// 		uintV prev_edge = std::get<0>(edgelist[i - 1]);
// 		std::get<1>(segscan_vec[i]) = (curr_edge != prev_edge) ? 1 : 0;
// 		std::get<0>(segscan_vec[i]) *= std::get<1>(segscan_vec[i]);
// 	}
// }


// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::suffix_first_flag(std::vector<tuple_type>& segscan_vec){
// 	uintV firstnode = std::get<0>(edgelist.front());
// 	uintV remote_next = mxx::left_shift(firstnode, comm);
// 	uintV last_edge = std::get<0>(edgelist.back());

// 	// If last elem == the first one on the next p
// 	if (comm.rank() != comm.size() - 1) {
// 		std::get<1>(segscan_vec[edgelist.size() - 1]) = (last_edge == remote_next) ? 0 : 1;
// 	} else {
// 		std::get<1>(segscan_vec[edgelist.size() - 1]) = 1;
// 	}

// 	// local segment
// 	for(size_t i = 0 ; i < edgelist.size() - 1; i++){
// 		uintV curr_edge = std::get<0>(edgelist[i]);
// 		uintV next_edge = std::get<0>(edgelist[i + 1]);
// 		std::get<1>(segscan_vec[i]) = (curr_edge != next_edge) ? 1 : 0;
// 	}
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::redistribute_edges(std::vector<tuple_type>& segscan_vec){
// 	std::vector<std::vector<tuple_type>> sendmatrix;
// 	sendmatrix.resize(size);
// 	for(size_t i = 0; i < edgelist.size(); i++){
// 		int dest_pe = std::get<0>(segscan_vec[i]);
// 		sendmatrix[dest_pe].emplace_back(edgelist[i]);
// 	}

// 	std::vector<size_t> sendcounts(size);
// 	for (int i = 0; i < size; ++i) {
// 	  sendcounts[i] = sendmatrix[i].size();
// 	}

// 	/* convert sendmatrix to sendvector */
// 	std::vector<tuple_type> sendvector;
// 	int total_send_size = 0;
// 	for (int i = 0; i < size; ++i) {
// 	  total_send_size += sendmatrix[i].size();
// 	  sendvector.insert(sendvector.end(), sendmatrix[i].begin(), sendmatrix[i].end());
// 	}
// 	sendvector.shrink_to_fit();
// 	assert(total_send_size == sendvector.size());

// 	// std::vector<tuple_type> recvvector;
// 	edgelist = mxx::all2allv(sendvector, sendcounts, mxx::comm(MPI_COMM_WORLD));
// 	local_m = edgelist.size();
	
// 	#if TESTEDGEDIST
// 		/* now we have the redistributed edges in recvvector */
// 		std::cout << "PE: " << rank << " | Number of edges after redistribution: " << edgelist.size() << std::endl;

// 		// size_t global_size, local_size = recvvector.size();
// 		// MPI_Allreduce(&local_size, &global_size, 1, MPI_UNSIGNED_LONG, MPI_SUM, MPI_COMM_WORLD);

// 		// if (rank == 0) std::cout << "Total edges after redistribution: " << global_size << std::endl;
// 	#endif	
// }



// /* debuging test -- getLocalDegreePairs */
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::test_degree(std::vector<tuple_type>& segscan_vec,std::vector<tuple_type>& degree_pair){
// 	//segPair is (degree, segment logical)
// 	// send last item to next processor
// 	uintV firstdeg = std::get<0>(segscan_vec.front());
// 	uintV remote_next = mxx::left_shift(firstdeg, comm);

// 	uintV node, deg; 
// 	for(size_t i = 0; i < edgelist.size()-1; i++){
// 		if(std::get<0>(segscan_vec[i]) != std::get<0>(segscan_vec[i+1]) - 1){
// 			node = std::get<0>(edgelist[i]);
// 			deg = std::get<0>(segscan_vec[i]);
// 			degree_pair.push_back(std::pair(node, deg));
// 		}
// 	}
// 	if(comm.rank() != comm.size()-1){
// 		deg = std::get<0>(segscan_vec.back());
// 		if (remote_next - 1 != deg){
// 			node = std::get<0>(edgelist.back());
// 			degree_pair.push_back(std::pair(node, deg));
// 		}
// 	}else{
// 		if(std::get<0>(segscan_vec.back()) != std::get<0>(segscan_vec.back()) - 1){
// 			node = std::get<0>(edgelist.back());
// 			deg = std::get<0>(segscan_vec.back());
// 			degree_pair.push_back(std::pair(node, deg));
// 		}
// 	}
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::get_total_edges(){
// 	mxx::datatype mpi_uintV = mxx::get_datatype<uintV>();

// 	uint64_t local_size = edgelist.size();
// 	uint64_t global_size = 0;
// 	MPI_Allreduce(&local_size, &global_size, 1, mpi_uintV.type(), MPI_SUM, comm);
// 	this->glob_m = global_size;
// }

// // template <typename uintV, typename tuple_type>
// // void DistributedReader<uintV, tuple_type>::get_nodeid_splits(){
// // 	mxx::datatype mpi_uintV = mxx::get_datatype<uintV>();
// // 	uintV start_vertex = std::get<0>(edgelist.front());
// // 	start_vertices.resize(size);
// // 	MPI_Allgather(&start_vertex, 1, mpi_uintV.type(), start_vertices.data(), 1,  mpi_uintV.type(), comm);
	
// // 	uintV end_vertex;
// // 	if (rank == size - 1) end_vertex = std::get<0>(edgelist.back());
// // 	MPI_Bcast(&end_vertex, 1, mpi_uintV.type(), size - 1, comm);
// // 	start_vertices.push_back(end_vertex + 1); //EXCLUSIVE

// // 	#if TESTEDGEDIST
// // 		for (int i = 0; i < size; i++) {
// // 			if (rank == i) {
// // 				std::cout << "Rank " << rank << ": front vertex = (" << std::get<0>(edgelist.front()) 
// // 							<< ", " << std::get<1>(edgelist.front()) << "), back vertex = (" 
// // 							<< std::get<0>(edgelist.back()) << ", " << std::get<1>(edgelist.back()) << ")" << std::endl;
// // 			}
// // 			MPI_Barrier(MPI_COMM_WORLD);
// // 		}
// // 		MPI_Barrier(MPI_COMM_WORLD);
// // 		if (rank == 1) {
// // 			std::cout << "start_vertices: ";
// // 			for (size_t i = 0; i < start_vertices.size(); i++) {
// // 				std::cout << start_vertices[i] << " ";
// // 			}
// // 			std::cout << std::endl;
// // 		}

// // 	#endif
// // }



// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::degree_based_partitioning(std::vector<tuple_type> &old2newID){
// 	// if(rank == 0) {
// 	// 	std::cout << "Starting degree based partitioning/repartitioning with total " << glob_m << " edges." << std::endl;
// 	// }
// 	if (local_m == 0) {
// 		std::cerr << "Graph TOO SMALL for these many PROCs. " << std::endl;
// 		exit(-1);
// 	}

// 	#if 0
// 		std::sort(edgelist.begin(), edgelist.end(), [](const tuple_type& a, const tuple_type& b) {
// 			if (std::get<0>(a) != std::get<0>(b))
// 				return std::get<0>(a) < std::get<0>(b);
// 			return std::get<1>(a) < std::get<1>(b);
// 		});

// 		std::vector<tuple_type> unique_edgelist;
// 		unique_edgelist.reserve(edgelist.size());
// 		for (size_t i = 0; i < edgelist.size(); ++i) {
// 			if (i == 0 || edgelist[i] != edgelist[i - 1]) {
// 				unique_edgelist.push_back(edgelist[i]);
// 			}
// 		}
// 		unique_edgelist.shrink_to_fit();
// 		if (edgelist.size() != unique_edgelist.size()) {
// 			std::cerr << "Error start of degree_based_partitioning: edgelist size (" << edgelist.size() << ") != unique_edgelist size (" << unique_edgelist.size() << ")" << std::endl;
// 		}
// 		assert(edgelist.size() == unique_edgelist.size());
// 	#endif

// 	std::vector<tuple_type> degrees_before; /* distributed vector */
// 	std::vector<tuple_type> deghist_before; /* distributed vector */
// 	std::vector<tuple_type> degrees_after; /* distributed vector */
// 	std::vector<tuple_type> deghist_after; /* distributed vector */

// 	/* Stats before repartitionging */
// 	sort_pairs_L2HF(edgelist);
// 	compute_degree(degrees_before);
// 	compute_degree_histogram(degrees_before, deghist_before);
// 	print_load_imbalance();

// 	/* Call the graph repartitioning operation on COO graph */
// 	repartition_graph(degrees_before, old2newID);

// 	/* Stats after repartitionging */
// 	sort_pairs_L2HF(edgelist);
// 	compute_degree(degrees_after);
// 	compute_degree_histogram(degrees_after, deghist_after);
// 	print_load_imbalance();

// 	/* print the degree histogram before and after repartitioning */
// 	compare_degree_distribution(deghist_before, deghist_after);

// 	// std::sort(edgelist.begin(), edgelist.end(), [](const tuple_type& a, const tuple_type& b) {
// 	// 	if (std::get<0>(a) != std::get<0>(b))
// 	// 		return std::get<0>(a) < std::get<0>(b);
// 	// 	return std::get<1>(a) < std::get<1>(b);
// 	// });

// 	/* make sure the old2newID is sorted by oldId right now */
// 	sort_pairs_L2HF(old2newID);

// /***********************************/
// 	MPI_Barrier(MPI_COMM_WORLD);
// 	unsigned long long local_size = edgelist.size();
// 	unsigned long long global_size = 0;
// 	MPI_Allreduce(&local_size, &global_size, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
// 	// if(rank == 0) {
// 	// 	std::cout << "Ending degree based partitioning/repartitioning with total " << global_size << " edges." << std::endl;
// 	// }
// }

// /***********************************************************************/
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::sort_pairs_H2LF(std::vector<tuple_type> &vec) {
// 	std::sort(vec.begin(), vec.end(),
// 		[](const tuple_type& a, const tuple_type& b) {
// 			return std::get<0>(a) > std::get<0>(b);
// 	});
// }

// /* sort a vector of pair from low to high using its .first values*/
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::sort_pairs_L2HF(std::vector<tuple_type> &vec) {
// 	std::sort(vec.begin(), vec.end(),
// 		[](const tuple_type& a, const tuple_type& b) {
// 			return std::get<0>(a) < std::get<0>(b);
// 	});
// }

// /* sort a vector of pair from high to low using its .second valuse */
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::sort_pairs_H2LS(std::vector<tuple_type> &vec) {
// 	std::sort(vec.begin(), vec.end(),
// 		[](const tuple_type& a, const tuple_type& b) {
// 			return std::get<1>(a) > std::get<1>(b);
// 	});
// }

// /* sort a vector of pair from high to low using its .second valuse */
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::sort_pairs_L2HS(std::vector<tuple_type> &vec) {
// 	std::sort(vec.begin(), vec.end(),
// 		[](const tuple_type& a, const tuple_type& b) {
// 			return std::get<1>(a) < std::get<1>(b);
// 	});
// }
// /***********************************************************************/
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::compute_degree(std::vector<tuple_type> &deg) {
// 	/* compute the degree of each locally stored vertex using (elem.first) */
// 	uintV curr_vtx = std::get<0>(edgelist[0]);
// 	uintV curr_vtx_deg = 0;

// 	deg.reserve(edgelist.size());
// 	for (const auto& elem : edgelist) {
// 		if (std::get<0>(elem) == curr_vtx) {
// 			curr_vtx_deg++;
// 		} else {
// 			deg.emplace_back(curr_vtx, curr_vtx_deg);
// 			curr_vtx = std::get<0>(elem);
// 			curr_vtx_deg = 1;
// 		}
// 	}
// 	deg.emplace_back(curr_vtx, curr_vtx_deg);
// 	deg.shrink_to_fit();
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::compute_degree_histogram(std::vector<tuple_type> &deg, std::vector<tuple_type> &deghist) {
// 	std::vector<tuple_type> localdeg = deg;

// 	sort_pairs_L2HS(localdeg);
// 	/* for each localdeg element with the same .second element, sum their .first and put it in deghist */
// 	deghist.reserve(localdeg.size());
// 	/* .first == degree, .second = count */
// 	tuple_type curr{std::get<1>(localdeg[0]), 0}; 
// 	for (const auto& elem : localdeg) {
// 		if (std::get<1>(elem) == std::get<0>(curr)) {
// 			std::get<1>(curr)++;
// 		} else {
// 			deghist.push_back(curr);
// 			std::get<0>(curr) = std::get<1>(elem);
// 			std::get<1>(curr) = 1;
// 		}
// 	}
// 	deghist.push_back(curr);
// 	deghist.shrink_to_fit();

// 	/* Gather the deghist arrays to PE 0 */
// 	std::vector<tuple_type> all_deghist = mxx::gatherv(deghist, 0, comm);

// 	/* now merge the deghist information into a final global histogram on PE 0 */
// 	if(rank == 0){
// 		/* sort the globally accumulated results using low to high degree (.first) */
// 		sort_pairs_L2HF(all_deghist);

// 		std::vector<tuple_type> tmp;
// 		tmp.reserve(all_deghist.size());
// 		/* merge the deghist information into the final global histogram */
// 		tuple_type curr{std::get<0>(all_deghist[0]), 0};
// 		for (const auto& elem : all_deghist) {
// 			if (std::get<0>(elem) == std::get<0>(curr)) {
// 				std::get<1>(curr) += std::get<1>(elem);
// 			} else {
// 				tmp.push_back(curr);
// 				std::get<0>(curr) = std::get<0>(elem);
// 				std::get<1>(curr) = std::get<1>(elem);
// 			}
// 		}
// 		tmp.push_back(curr);
// 		tmp.shrink_to_fit();

// 		deghist.swap(tmp); //now global hist is in rank 0
// 	}
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::print_load_imbalance() {
// 	uintV local_load = edgelist.size();
// 	uintV global_load = 0;
// 	mxx::datatype mpi_uintV = mxx::get_datatype<uintV>();
// 	MPI_Allreduce(&local_load, &global_load, 1, mpi_uintV.type(), MPI_SUM, comm);

// 	double avg_load = static_cast<double>(global_load) / size;

// 	uintV max_load = 0;
// 	MPI_Allreduce(&local_load, &max_load, 1, mpi_uintV.type(), MPI_MAX, comm);
// 	double load_imbalance = static_cast<double>(max_load) / avg_load;

// 	if (rank == 0) {
// 		std::cout << "Global edges: " << global_load << " || ";
// 		std::cout << "Max edges: " << max_load << " || ";
// 		std::cout << "Load imbalance (max/avg): " << load_imbalance << std::endl;
// 	}
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::compare_degree_distribution(std::vector<tuple_type> &before,
// 		std::vector<tuple_type> &after) {
// 	if (rank == 0) {
// 		assert(before.size() > 0);
// 		assert(after.size() > 0);
// 		if (before.size() != after.size()) {
// 			std::cerr << "Degree distribution size mismatch: before=" << before.size() << ", after=" << after.size() << std::endl;
// 			throw std::runtime_error("Degree distribution size mismatch");
// 		}
// 		for (size_t i = 0; i < before.size(); ++i) {
// 			if (before[i] != after[i]) {
// 				std::cerr << "Degree distribution mismatch at index " << i << ": before=("
// 					<< std::get<0>(before[i]) << "," << std::get<1>(before[i]) << "), after=("
// 					<< std::get<0>(after[i]) << "," << std::get<1>(after[i]) << ")" << std::endl;
// 				throw std::runtime_error("Degree distribution mismatch");
// 			}
// 		}
// 	}
// }

// /********************************************************************/
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::repartition_graph(std::vector<tuple_type> &senddeg, std::vector<tuple_type> &old2newID) {
// 	#if 0
// 		std::sort(edgelist.begin(), edgelist.end(), [](const tuple_type& a, const tuple_type& b) {
// 			if (std::get<0>(a) != std::get<0>(b))
// 				return std::get<0>(a) < std::get<0>(b);
// 			return std::get<1>(a) < std::get<1>(b);
// 		});

// 		std::vector<tuple_type> unique_edgelist;
// 		unique_edgelist.reserve(edgelist.size());
// 		for (size_t i = 0; i < edgelist.size(); ++i) {
// 			if (i == 0 || edgelist[i] != edgelist[i - 1]) {
// 				unique_edgelist.push_back(edgelist[i]);
// 			}
// 		}
// 		unique_edgelist.shrink_to_fit();
// 		if (edgelist.size() != unique_edgelist.size()) {
// 			std::cerr << "Error start of repartition graph: edgelist size (" << edgelist.size() << ") != unique_edgelist size (" << unique_edgelist.size() << ")" << std::endl;
// 		}
// 		assert(edgelist.size() == unique_edgelist.size());
// 	#endif

// 	/* redistribute degree array elements such that sum of local second.pair after 
// 	distribution is roughly global_wt / dcomm.nsize_*/
// 	std::vector<tuple_type> recvdeg;
// 	equally_redistribute(senddeg, recvdeg);
// 	// print_stuff("after equally_distribute");
// 	#if 0
// 		std::sort(edgelist.begin(), edgelist.end(), [](const tuple_type& a, const tuple_type& b) {
// 			if (std::get<0>(a) != std::get<0>(b))
// 				return std::get<0>(a) < std::get<0>(b);
// 			return std::get<1>(a) < std::get<1>(b);
// 		});

// 		unique_edgelist.clear();
// 		unique_edgelist.reserve(edgelist.size());
// 		for (size_t i = 0; i < edgelist.size(); ++i) {
// 			if (i == 0 || edgelist[i] != edgelist[i - 1]) {
// 				unique_edgelist.push_back(edgelist[i]);
// 			}
// 		}
// 		unique_edgelist.shrink_to_fit();
// 		if (edgelist.size() != unique_edgelist.size()) {
// 			std::cerr << "Error after equally distribute : edgelist size (" << edgelist.size() << ") != unique_edgelist size (" << unique_edgelist.size() << ")" << std::endl;
// 		}
// 		assert(edgelist.size() == unique_edgelist.size());
// 	#endif
// 	/* using senddeg and recvdeg information, perform the final shuffle of the coo */
// 	shuffle_coo(senddeg, recvdeg);
// 	// print_stuff("after shuffle_coo");

// 	#if 0
// 		std::sort(edgelist.begin(), edgelist.end(), [](const tuple_type& a, const tuple_type& b) {
// 			if (std::get<0>(a) != std::get<0>(b))
// 				return std::get<0>(a) < std::get<0>(b);
// 			return std::get<1>(a) < std::get<1>(b);
// 		});

// 		unique_edgelist.clear();
// 		unique_edgelist.reserve(edgelist.size());
// 		for (size_t i = 0; i < edgelist.size(); ++i) {
// 			if (i == 0 || edgelist[i] != edgelist[i - 1]) {
// 				unique_edgelist.push_back(edgelist[i]);
// 			}
// 		}
// 		unique_edgelist.shrink_to_fit();
// 		if (edgelist.size() != unique_edgelist.size()) {
// 			std::cerr << "Error after shuffle_coo: edgelist size (" << edgelist.size() << ") != unique_edgelist size (" << unique_edgelist.size() << ")" << std::endl;
// 		}
// 		assert(edgelist.size() == unique_edgelist.size());
// 	#endif

// 	/* relabel graph */
// 	relabel_graph(old2newID);
// 	// print_stuff("after relabel_graph");

// 	/* update dcomm to correctly represent the new graph partitioning */
// 	update_communicator();
// 	// print_stuff("after update_communicator");
// }

// template <typename uintV, typename tuple_type>
// tuple_type DistributedReader<uintV, tuple_type>::key_val_pair_bsearch(std::vector<tuple_type> &vec, uintV key) {
// 	auto it = std::lower_bound(vec.begin(), vec.end(), key,
// 		[](const tuple_type& a, const uintV& b) { return std::get<0>(a) < b;});

// 	if (it != vec.end() && std::get<0>(*it) == key) {
// 		return *it;
// 	} else {
// 		return std::make_pair(-1, -1); // Not found
// 	}
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::equally_redistribute(std::vector<tuple_type> &oldv,
// 	std::vector<tuple_type> &newv) {
// 	/* sort the oldv array in decreasing order of degree (oldv.second) */
// 	sort_pairs_H2LS(oldv);
// 	/* Souvi: this kinda works, ideally we need a sorting here for perfect round-robin */

// 	/* prepare the sendcounts array accordingly */
// 	std::vector<size_t> sendcounts(size, 0);
// 	size_t items_per_rank = static_cast<size_t>(oldv.size()) / size;
// 	size_t remainder = static_cast<size_t>(oldv.size()) % size;
// 	for (size_t i = 0; i < size; i++) {
// 			sendcounts[i] = items_per_rank + (i < remainder ? 1 : 0);
// 	}

// 	/* call the custom many2many function */
// 	// dcomm.many2many<tuple_type>(oldv, sendcounts, newv);
// 	newv = mxx::all2allv(oldv, sendcounts, comm);

// 	/* reverse sort newv once more just to make sure things are highest to lowest */
// 	sort_pairs_H2LS(newv);

// 	/* allocate item to different processors in round robin fashion */
// 	/* also prepare the secondcount array simultaneously */
// 	sendcounts.assign(size, 0);
// 	std::vector<tuple_type> tmp_u(newv.size()); /* using this for sorting, then will receive here */

// 	for (size_t i = 0; i < newv.size(); i++) {
// 		tmp_u[i] = newv[i];
// 		std::get<1>(tmp_u[i]) = static_cast<uintV>(i % size);
// 		sendcounts[std::get<1>(tmp_u[i])]++;
// 	}

// 	/* sort the new items according to the PE's I'll send them to (elem.second) */
// 	sort_pairs_L2HS(tmp_u);

// 	/* Now, add the real .second values from tmp_u array (n log n) complexity */
// 	sort_pairs_L2HF(newv);  /* sort newv based on .first values */

// 	for (auto &elem : tmp_u) {
// 		uintV key = std::get<0>(elem);
// 		tuple_type val = key_val_pair_bsearch(newv, key);
// 		std::get<1>(elem) = std::get<1>(val);
// 	}

// 	/* time for another many2many */
// 	// dcomm.many2many<tuple_type>(tmp_u, sendcounts, newv);
// 	newv = mxx::all2allv(tmp_u, sendcounts, comm);

// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::shuffle_coo(std::vector<tuple_type> &sdeg, 
// 	std::vector<tuple_type> &rdeg) {
// 	std::vector<tuple_type> spe;
// 	get_send_pe_from_recv_deg(spe, rdeg);

// 	/* initialize scount, and sptr vectors */
// 	std::vector<size_t> scounts(size, 0);
// 	std::vector<uintV> sptr(size, 0);

// 	/* prepare the send vector */
// 	sort_pairs_L2HF(spe); /* sort spe based on .first values */
// 	sort_pairs_L2HF(sdeg); /* sort sdeg based on .first values */

// 	/* make sure the .first item is exactly same in spe and sdeg */
// 	for (int i = 0; i < spe.size(); i++) {
// 			if (std::get<0>(spe[i]) != std::get<0>(sdeg[i])) {
// 					std::cout << "FATAL ERROR: sendpe and sdeg don't match in size or values " << std::endl;
// 					MPI_Abort(MPI_COMM_WORLD, -1);
// 			}
// 	}

// 	for (size_t i = 0; i < sdeg.size(); i++) {
// 			int pe = std::get<1>(spe[i]);
// 			scounts[pe] += std::get<1>(sdeg[i]);
// 	}

// 	/* prepare the sptr to correctly point towards the index allocated for each processor */
// 	for (int i = 1; i < size; i++) {
// 			sptr[i] = sptr[i - 1] + scounts[i - 1];
// 	}

// 	/* Make sure spe is sorted low to high using .first before any binary search */
// 	sort_pairs_L2HF(spe);

// 	/* initialize and allocate memory for tmpbuf properly */ /* MEM !! */
// 	std::vector<tuple_type> tmpbuf(edgelist.size());
// 	uintV curr_u = std::get<0>(edgelist[0]);
// 	int currpe = std::get<1>(key_val_pair_bsearch(spe, curr_u));

// 	for (tuple_type elem : edgelist) {
// 		uintV u = std::get<0>(elem);
// 		if (u == curr_u) {
// 			tmpbuf[sptr[currpe]] = elem;
// 			sptr[currpe]++;
// 		} else {
// 			curr_u = u;
// 			currpe = std::get<1>(key_val_pair_bsearch(spe, curr_u));
// 			// if (currpe < 0) std::cout << "WTH !!" << std::endl;
// 			tmpbuf[sptr[currpe]] = elem;
// 			sptr[currpe]++;
// 		}
// 	}

// 	/* to save memory: edgelist now will point towards tmpbuf and release it's original memory */
// 	edgelist.swap(tmpbuf);
// 	tmpbuf.clear();
// 	tmpbuf.shrink_to_fit();

// 	/* allocate enough space using recvdeg array for receive buffer */
// 	std::vector<tuple_type> recvedgelist;

// 	/* call the many2many function */
// 	// dcomm.many2many<tuple_type>(edgelist, scounts, recvedgelist);
// 	recvedgelist = mxx::all2allv(edgelist, scounts, comm);

// 	/* make edgelist point to recvedgelist and vice versa */
// 	edgelist.swap(recvedgelist);
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::get_send_pe_from_recv_deg(std::vector<tuple_type> &sendpe, std::vector<tuple_type> &recvdeg) {
// 	/* Each PE knows which vertices to receive, but doesn't know what all to send to which PE */

// 	/* get the owner processor info in tmpbuf (recvbuf) */
// 	std::vector<tuple_type> tmpbuf = recvdeg;
// 	for (uintV i = 0; i < recvdeg.size(); i++) {
// 		// int pe = dcomm.idx2rank(recvdeg[i].first);
// 		std::get<1>(tmpbuf[i]) = PE(std::get<0>(recvdeg[i])); /* now it points to the PE to send the request to */
// 	}

// 	/* sort it by PE in tmpbuf */
// 	sort_pairs_L2HS(tmpbuf);

// 	/* exchange tmpbuf info with relevant Processors to know what all I'll send to whom */
// 	std::vector<size_t> tmpbuf_scounts(size, 0);
// 	for (const auto& elem : tmpbuf) {
// 		tmpbuf_scounts[std::get<1>(elem)]++;
// 	}

// 	/* now that scounts is built, make .second all my rank, so I can get back the info */
// 	for (auto &elem : tmpbuf) std::get<1>(elem) = static_cast<uintV>(rank);

// 	/* perform the many2many operation to get the prelim info of sendbuf */
// 	//   dcomm.many2many<tuple_type>(tmpbuf, tmpbuf_scounts, sendpe);
// 	sendpe = mxx::all2allv(tmpbuf, tmpbuf_scounts, comm);
// }

// /* change coo.second / vertex v of (u,v) if it is a hit in my idmap */
// template <typename uintV, typename tuple_type>
// uintV DistributedReader<uintV, tuple_type>::change_v_item(uintV oldquery, const std::vector<tuple_type> &idmap, int8_t* sign_ptr) {
//   /* Note: idmap must be already sorted w.r.t .oldid parameter */
//   /* This is very important */
// 	if (*sign_ptr < 0){
// 		/* find the corresponding new ID in the idmap */
// 		auto it = std::lower_bound(idmap.begin(), idmap.end(), oldquery, 
// 		[](const tuple_type& entry, uintV value) {
// 			return std::get<0>(entry) < value;
// 		});

// 		/* if match found, return the new ID */
// 		if (it != idmap.end() && std::get<0>(*it) == oldquery){
// 			*sign_ptr = 1; /* mark it as changed */
// 			uintV newquery = std::get<1>(*it);
// 			// if (newquery == 6338) std::cout << "PE: "<< rank << " | old: " << oldquery << " -> new: " << newquery << std::endl;
// 			return newquery;

// 		}
// 	}

//   return oldquery;
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::send_right(std::vector<tuple_type> &data) {
// 	mxx::datatype mpi_type = mxx::get_datatype<tuple_type>();

// 	int nextpe = (rank + 1) % size;
// 	int prvpe = (rank - 1 + size) % size;

// 	int32_t sendsize = data.size();
// 	int32_t recvsize = 0;

// 	/* communicate the size of data to send with next */
// 	MPI_Request size_req;
// 	MPI_Isend(&sendsize, 1, MPI_INT32_T, nextpe, 0, comm, &size_req);
// 	MPI_Recv(&recvsize, 1, MPI_INT32_T, prvpe, 0, comm, MPI_STATUS_IGNORE);
// 	MPI_Wait(&size_req, MPI_STATUS_IGNORE);

// 	/* allocate buffer for received data */
// 	std::vector<tuple_type> recvbuf(recvsize);

// 	/* perform the final communication */
// 	MPI_Request data_req;
// 	MPI_Isend(data.data(), sendsize, mpi_type.type(), nextpe, 0, comm, &data_req);
// 	MPI_Recv(recvbuf.data(), recvsize, mpi_type.type(), prvpe, 0, comm, MPI_STATUS_IGNORE);
// 	MPI_Wait(&data_req, MPI_STATUS_IGNORE);

// 	/* exchange data and recvbuf objects */
// 	data.swap(recvbuf);
// 	recvbuf.clear();
// 	recvbuf.shrink_to_fit();
// 	data.shrink_to_fit(); // Souvi added, Needed ??
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::relabel_graph( std::vector<tuple_type> &idmap) {
// 	/* Get total number of unique u vertices (edgelist.first) stored locally */
// 	sort_pairs_L2HF(edgelist);

// 	uintV curr_u = std::get<0>(edgelist[0]);
// 	uintV unique_u = 1;
// 	for (auto &elem : edgelist) {
// 		if (std::get<0>(elem) != curr_u) {
// 			curr_u = std::get<0>(elem);
// 			unique_u++;
// 		}
// 	}

// 	/* exclusive prefix sum unique_u and store output in starting_uid */
// 	uintV starting_uid = 0;
// 	mxx::datatype mpi_uintV = mxx::get_datatype<uintV>();
// 	MPI_Exscan(&unique_u, &starting_uid, 1, mpi_uintV.type(), MPI_SUM, comm);

// 	idmap.resize(unique_u);
// 	uintV curr_idx = 0;
// 	uintV curr_new_id = starting_uid;
// 	idmap[curr_idx] = {std::get<0>(edgelist[0]), curr_new_id};

// 	/* change the .first / _u ID of {u,v} pairs from old IDs to new IDs */

// 	for (auto& elem : edgelist) {
// 		if (std::get<0>(elem) != std::get<0>(idmap[curr_idx])) {
// 			curr_idx++;
// 			curr_new_id++;
// 			if(curr_idx >= unique_u) std::cout << "SMTH IS WRONG " << std::endl;
// 			idmap[curr_idx] = {std::get<0>(elem), curr_new_id};
// 		}
// 		std::get<0>(elem) = std::get<1>(idmap[curr_idx]);
// 	}

// 	#if 0
// 		for (size_t i = 0; i < edgelist.size() - 1 ; i++) {
// 			if (edgelist[i] == edgelist[i + 1]) {
// 				std::cout << "Half RELABEL: Duplicate edge found at index " << i << " and " << i + 1 << ": (" 
// 							<< std::get<0>(edgelist[i]) << ", " << std::get<1>(edgelist[i]) << ")" << std::endl;
// 			}
// 		}

// 		/* make sure each .first element in idmap is different */
// 		sort_pairs_L2HF(idmap);
// 		for (size_t i = 0; i < idmap.size()-1; i++) assert(idmap[i].first != idmap[i+1].first);

// 		/* make sure each .second element in idmap is different */
// 		sort_pairs_L2HS(idmap);
// 		for (size_t i = 0; i < idmap.size()-1; i++) assert(idmap[i].second != idmap[i+1].second);
// 		// for (int i = 0; i < size; i++) {
// 			// if (rank == i) std::cout << "PE: " << rank << " | StartNewID: " << idmap[0].second << " | EndNewID: " << idmap[idmap.size()-1].second << std::endl;
// 			// MPI_Barrier(comm);	
// 		// }

// 	#endif

// 	/* updated vector keeps track of which v IDs got updated to newID already  */
// 	std::vector<int8_t> updated(edgelist.size(), -1); 

// 	/* Now we deal witwh the _v IDs since we don't own them all */

// 	/* First sort the idmaps w.r.t old_values (.first is old) */
// 	sort_pairs_L2HF(idmap);

// 	#if 0 // Use it for debugging 
// 		uintV unmodified = 0;
// 		// for (auto &elem : edgelist) unmodified += (std::get<1>(elem) < 0) ? 1 : 0;
// 		for(auto &u : updated) unmodified += (u < 0)? 1 : 0;
// 		uintV global_unmodified = 0;
// 		// dcomm.allreduce_sum<uintV>(&unmodified, &global_unmodified, 1);
// 		MPI_Allreduce(&unmodified, &global_unmodified, 1, mpi_uintV.type(), MPI_SUM, comm);
// 		if (rank == 0) std::cout << "Global unmodified: " << global_unmodified << std::endl;
// 	#endif 

// 	for (int32_t i = 0; i < size; i++) {
// 		/* right shift the idmap vector */
// 		send_right(idmap);

// 		/* oldID -> newID for all vertices whose IDMAP stored in current idmap */
// 		for (size_t idx = 0; idx < edgelist.size(); ++idx) {
// 			// std::get<1>(edgelist[idx]) = change_v_item(std::get<1>(edgelist[idx]), idmap, &(updated[idx]));
// 			edgelist[idx].second = change_v_item(edgelist[idx].second, idmap, &(updated[idx]));
// 		}

// 		#if 0 // Use it for debugging
// 			/* check how many unmodified vertices are remaining */
// 			unmodified = 0;
// 			// for (auto &elem : edgelist) unmodified += (std::get<1>(elem) < 0) ? 1 : 0;
// 			for(auto &u : updated) unmodified += (u < 0)? 1 : 0;
// 			MPI_Allreduce(&unmodified, &global_unmodified, 1, mpi_uintV.type(), MPI_SUM, comm);
// 			if (rank == 0) std::cout << "Global unmodified: " << global_unmodified << std::endl;
// 		#endif 
// 	}
// 	// std::cout << "idmap vector after relabeling:" << std::endl;
// 	// for (const auto& entry : idmap) {
// 	// 	std::cout << "(" << std::get<0>(entry) << ", " << std::get<1>(entry) << ") ";
// 	// }
// 	// std::cout << std::endl;
// 	#if 0
// 		for (size_t i = 0; i < edgelist.size() - 1 ; i++) {
// 			if (edgelist[i] == edgelist[i + 1]) {
// 				std::cout << "Full RELABEL: Duplicate edge found at index " << i << " and " << i + 1 << ": (" 
// 							<< std::get<0>(edgelist[i]) << ", " << std::get<1>(edgelist[i]) << ")" << std::endl;
// 			}
// 		}
// 	#endif

// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::update_communicator(){
// 	std::sort(edgelist.begin(), edgelist.end(), [](const tuple_type& a, const tuple_type& b) {
// 		if (std::get<0>(a) != std::get<0>(b))
// 			return std::get<0>(a) < std::get<0>(b);
// 		return std::get<1>(a) < std::get<1>(b);
// 	});

// 	#if 0
// 		for (size_t i = 0; i < edgelist.size() - 1 ; i++) {
// 			if (edgelist[i] == edgelist[i + 1]) {
// 				std::cout << "Duplicate edge found at index " << i << " and " << i + 1 << ": (" 
// 							<< std::get<0>(edgelist[i]) << ", " << std::get<1>(edgelist[i]) << ")" << std::endl;
// 			}
// 		}
// 	#endif
	
// 	#if 0
// 		std::vector<tuple_type> unique_edgelist;
// 		unique_edgelist.reserve(edgelist.size());
// 		for (size_t i = 0; i < edgelist.size(); ++i) {
// 			if (i == 0 || edgelist[i] != edgelist[i - 1]) {
// 				unique_edgelist.push_back(edgelist[i]);
// 			}
// 		}
// 		unique_edgelist.shrink_to_fit();
// 		assert(edgelist.size() == unique_edgelist.size());
// 	#endif

// 	/* make it one index */
// 	for(size_t i = 0; i < edgelist.size(); i++){
// 		edgelist[i].first++;
// 		edgelist[i].second++;
// 	}

//     local_m = edgelist.size();
// 	uintV max_val_in_curr_PE = edgelist.back().first;

// 	start_vertices.clear();
// 	start_vertices.resize(size + 1, 0);
//     /* curr_pe will put start_vertices[curr_pe+1] = maxval+1 */
//     start_vertices[rank + 1] = static_cast<uintV>(max_val_in_curr_PE + 1);
	

//     /* perform AlltoAllsum on start_vertices so all the processors know the final distribution */
//     mxx::datatype mpi_uintV = mxx::get_datatype<uintV>();
//     MPI_Allreduce(MPI_IN_PLACE, start_vertices.data(), start_vertices.size(), mpi_uintV.type(), MPI_SUM, comm);
// 	start_vertices[0] = 1; 	/* make it one index */
// }


// template class DistributedReader<uint32_t, std::tuple<uint32_t, uint32_t>>;
// template class DistributedReader<uint64_t, std::tuple<uint64_t, uint64_t>>;
template class DistributedReader<uint32_t, std::pair<uint32_t, uint32_t>>;
template class DistributedReader<uint64_t, std::pair<uint64_t, uint64_t>>;