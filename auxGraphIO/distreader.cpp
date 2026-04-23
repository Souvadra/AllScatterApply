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
      start_vertices(G.nodeid_splits),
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
	print_stuff("after initial read");
#endif
	// print_in_serial(edgelist, rank, nprocs);

	// make_graph_undirected(); //moved inside process_edge_list
#if INPUTVERBOSE
	print_stuff("after making undirected");
#endif
	
	#if 0
		/********************************/
		MPI_Barrier(MPI_COMM_WORLD);
		for (int i = 0; i < size; i++) {
			if (rank == i) {
				std::cout << "Rank " << rank << ": edgelist size = " << edgelist.size() << std::endl;
			}
			MPI_Barrier(MPI_COMM_WORLD);
		}

		/********************************/
	#endif 
	if(dist  == BLOCKVERTEX) {
		// #if DEBUGREADER
			if(rank == 0) std::cerr << "Distributing graph by vertex ID not implemented " << std::endl;
			return;
		// #endif
		// block_distribute_graph_by_vertex_id(vertices, edgelist);
		// redistribute_edges_wrt_vertex_id_dist(edgelist, vertices);
	}

	// if(dist == BLOCKEDGE){
	// 	distribute_graph_by_edge();
	// }
#if INPUTVERBOSE
	print_stuff("after distribution");
#endif
}
template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::get_dimensions(
        size_t &rows, size_t &cols, size_t &nnz, const char* filename) {

    MPI_File file;
    MPI_File_open(MPI_COMM_WORLD, filename, MPI_MODE_RDONLY, MPI_INFO_NULL, &file);

    rows = cols = nnz = 0;
    data_offset = 0;

    if (rank == 0) {
        MPI_Offset file_size;
        MPI_File_get_size(file, &file_size);

        const int CHUNK_SIZE = 4096;
        std::vector<char> buf(CHUNK_SIZE);

        MPI_Offset file_pos        = 0;   /* next byte to read from file   */
        std::string leftover;             /* partial line carried over      */
        MPI_Offset  leftover_start = 0;   /* file offset where leftover begins */
        bool found = false;

        while (file_pos < file_size && !found) {
            int to_read = (int)std::min((MPI_Offset)CHUNK_SIZE, file_size - file_pos);
            MPI_File_read_at(file, file_pos, buf.data(), to_read, MPI_CHAR, MPI_STATUS_IGNORE);

            /* build the working string: carry-over from last chunk + new bytes */
            std::string chunk       = leftover + std::string(buf.data(), to_read);
            MPI_Offset  chunk_start = leftover_start; /* file offset of chunk[0] */
            file_pos += to_read;
            leftover.clear();

            size_t pos = 0;
            while (pos < chunk.size()) {
                size_t nl = chunk.find('\n', pos);

                /* no newline in remainder → save as leftover for next chunk */
                if (nl == std::string::npos) {
                    leftover       = chunk.substr(pos);
                    leftover_start = chunk_start + (MPI_Offset)pos;
                    break;
                }

                std::string line = chunk.substr(pos, nl - pos);
                /* data_offset will be the byte immediately after this '\n' */
                MPI_Offset next_line_start = chunk_start + (MPI_Offset)(nl + 1);
                pos = nl + 1;

                /* strip Windows-style \r\n */
                if (!line.empty() && line.back() == '\r') line.pop_back();

                /* skip comment and blank lines */
                if (line.empty() || line[0] == '%') continue;

                /* attempt to parse "rows cols nnz" */
                std::istringstream iss(line);
                size_t r = 0, c = 0, n = 0;
                if ((iss >> r >> c >> n) && r > 0 && c > 0) {
                    rows = r; cols = c; nnz = n;
                    data_offset = next_line_start;
                    found = true;
                    break;
                }
            }
        }

        if (!found) {
            std::cerr << "Could not parse MTX dimensions from header of: "
                      << filename << std::endl;
            MPI_Abort(MPI_COMM_WORLD, -1);
        }
    }

    MPI_Bcast(&rows,        1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
    MPI_Bcast(&cols,        1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
    MPI_Bcast(&nnz,         1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
    MPI_Bcast(&data_offset, 1, MPI_OFFSET,        0, MPI_COMM_WORLD);

    MPI_File_close(&file);

    if ((rows != cols) && (rank == 0)) {
        std::cerr << "Not a square graph matrix in: " << filename << std::endl;
        std::cerr << "Rows: " << rows << ", Cols: " << cols
                  << ", NNZ: " << nnz << std::endl;
        MPI_Abort(MPI_COMM_WORLD, -1);
    }

#if INPUTVERBOSE
    if (rank == 0)
        std::cout << "Rank: " << rank
                  << " Rows: " << rows << ", Cols: " << cols << ", NNZ: " << nnz
                  << ", data_offset: " << data_offset << std::endl;
#endif
}
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::get_dimensions(size_t &rows, size_t &cols, size_t &nnz, const char* filename) {
// 	MPI_File file;

// 	MPI_File_open(MPI_COMM_WORLD, filename, MPI_MODE_RDONLY, MPI_INFO_NULL, &file);

// 	if (rank == 0) {
// 		char header[256];
// 		MPI_File_read_at(file, 0, header, 256, MPI_CHAR, MPI_STATUS_IGNORE);
// 		std::string header_str(header);
// 		// std::cout << "Header: " << header_str << std::endl;
		
// 		std::istringstream iss(header_str);
// 		iss >> rows >> cols >> nnz;
// 	}
// 	MPI_Bcast(&rows, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
// 	MPI_Bcast(&cols, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
// 	MPI_Bcast(&nnz, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);

// 	MPI_File_close(&file);

// 	if ((rows != cols) && (rank == 0)) {
// 		std::cerr << "Not a graph" << std::endl;
// 		std::cerr << "Rows: " << rows << ", Cols: " << cols << ", NNZ: " << nnz << std::endl;
// 		std::cerr << "Exiting..." << std::endl;
// 		exit(-1);
// 	}
// #if INPUTVERBOSE
// 	if (rank == 0) std::cout << "Rank: " << rank << " Rows: " << rows << ", Cols: " << cols << ", NNZ: " << nnz << std::endl;
// #endif
// }

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::read_and_put(char* filename) {

    MPI_File file;
    MPI_File_open(MPI_COMM_WORLD, filename, MPI_MODE_RDONLY, MPI_INFO_NULL, &file);

    MPI_Offset filesize;
    MPI_File_get_size(file, &filesize);

    /* partition only the data region — everything after the MTX header */
    MPI_Offset data_size  = filesize - data_offset;
    int64_t    block_size = data_size / size;
    int64_t    start_idx  = data_offset + rank * block_size;
    int64_t    end_idx    = (rank == size - 1)
                                ? filesize
                                : start_idx + block_size + READCHUNK; /* read a little extra */
    block_size = end_idx - start_idx;

    edgelist.reserve(block_size);

    char* buffer = new char[block_size + 1];
    MPI_File_read_at(file, start_idx, buffer, block_size, MPI_CHAR, MPI_STATUS_IGNORE);
    buffer[block_size] = '\0';
    MPI_File_close(&file);

    std::istringstream input_stream{std::string(buffer, block_size)};
    delete[] buffer;

    /* trim to the last complete line to avoid half-read edges */
    std::string buffer_str = input_stream.str();
    size_t last_idx = buffer_str.length() - 1;
    while (last_idx > 0) {
        if (buffer_str[last_idx] == '\n') {
            input_stream.str(buffer_str.substr(0, last_idx + 1));
            break;
        }
        last_idx--;
    }

    std::string line;

    /*
     * Every rank except rank 0 may have landed mid-line (because block
     * boundaries don't align to newlines).  Discard the first line so we
     * don't double-count it — rank (i-1) already read it as part of its
     * READCHUNK overshoot.
     * Rank 0 starts exactly at data_offset, so its first line is valid;
     * but we still call getline once to consume any leading blank/comment
     * lines that might have slipped in.
     */
    if (rank != 0) {
        std::getline(input_stream, line); /* discard partial first line */
    }

    while (std::getline(input_stream, line)) {
        /* skip any stray MTX comment lines within the data block */
        if (!line.empty() && line[0] == '%') continue;

        std::istringstream line_stream(line);
        uintV u, v;
        if (line_stream >> u >> v) {
            edgelist.emplace_back(u, v);
        }
    }
}
// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::read_and_put(char* filename) {
// 	/* get the overall size of the file */
// 	MPI_File file;
// 	MPI_File_open(MPI_COMM_WORLD, filename, MPI_MODE_RDONLY, MPI_INFO_NULL, &file);
// 	MPI_Offset filesize;
// 	MPI_File_get_size(file, &filesize);

// 	int64_t block_size = filesize / size;
// 	int64_t start_idx = rank * block_size;
// 	int64_t end_idx = (rank == size - 1) ? filesize : start_idx + block_size;
// 	if (rank < size - 1) {
// 		end_idx += READCHUNK; /* read extra and (hopefully not) regret later */
// 	}
// 	block_size = end_idx - start_idx;

// 	edgelist.reserve(block_size);

// 	// std::cout << "rank: " << rank << " block_size: " << block_size << " start_idx: " << start_idx << " end_idx: " << end_idx << std::endl;

// 	/********************/
// 	/* change from this */
// 	// char* buffer = new char[block_size];
// 	// MPI_File_read_at(file, start_idx, buffer, block_size, MPI_CHAR, MPI_STATUS_IGNORE);
// 	// // buffer[end_idx - start_idx] = '\0'; // Ensure null-termination
	
// 	// std::istringstream input_stream{std::string(buffer)};

// 	// std::string line;

// 	// /* remove the all info after the last `\n` character to remove half read data */
// 	// size_t strlen = input_stream.str().length();
// 	// size_t last_idx = strlen - 1;
// 	// while (last_idx > 0) {
// 	// 	if (input_stream.str()[last_idx] == '\n') {
// 	// 	input_stream.str(input_stream.str().substr(0, last_idx + 1));
// 	// 	break;
// 	// 	}
// 	// 	last_idx--;
// 	// }

// 	/********************/

// 	/********************/
// 	/* to this*/
// 	char* buffer = new char[block_size + 1]; // +1 for null terminator
//     MPI_File_read_at(file, start_idx, buffer, block_size, MPI_CHAR, MPI_STATUS_IGNORE);
//     buffer[block_size] = '\0'; // Ensure null-termination
//     MPI_File_close(&file);

//     std::istringstream input_stream{std::string(buffer, block_size)};
//     delete[] buffer; 

// 	std::string line;

//     /* remove the all info after the last `\n` character to remove half read data */
//     std::string buffer_str = input_stream.str();
//     size_t last_idx = buffer_str.length() - 1;
//     while (last_idx > 0) {
//         if (buffer_str[last_idx] == '\n') {
//             input_stream.str(buffer_str.substr(0, last_idx + 1));
//             break;
//         }
//         last_idx--;
//     }
// 	/********************/

// 	/* PE 0 doesn't care, other PE i doesn't have to care since PE i-1 will read it*/
// 	std::getline(input_stream, line);

// 	while (std::getline(input_stream, line)) {
// 		std::istringstream line_stream(line);
// 		uintV u, v;
// 		if (line_stream >> u >> v) {
// 		edgelist.emplace_back(u, v); // store edges with zero-based indexing
// 		}
// 	}

// 	/* remove the last element, which could be smth dummy */
// 	/* this should not change the correctness since we are reading around 512 bytes extra per processor anyway */
// 	// if (!edgelist.empty()) {
// 	//   edgelist.pop_back();
// 	// }
// }

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::shuffle_edgelist(size_t startvtxID, size_t endvtxID) {
	std::vector<size_t> startArr(size+1, 0);
	startArr[rank] = startvtxID;
	if (rank == size-1) startArr[rank+1] = endvtxID;

	MPI_Allreduce(MPI_IN_PLACE, startArr.data(), size+1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);

	/* Make sure nodeID_split is updated */
	start_vertices.resize(size+1);
	for (size_t i = 0; i < size+1; i++) {
		start_vertices[i] = static_cast<uintV>(startArr[i]);
	}

	std::vector<std::vector<tuple_type>> sbuf_per_pe;
	sbuf_per_pe.resize(size);

	std::vector<tuple_type> sbuf;
	std::vector<tuple_type> rbuf;
  
	/* assign each edge inside it's correct destination processor sendbuffer */
	for (auto edge : edgelist) {
		int dst_pe = std::distance(
			startArr.begin(), 
			std::upper_bound(startArr.begin(), startArr.end(), std::get<0>(edge))
		) - 1;
		assert(startArr[dst_pe] <= std::get<0>(edge));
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

	uintV v_per_pe = glob_n / size;
	uintV rem = glob_n % size; 

	uintV mystart, myend; // myend is exclusive
	if (rank < rem) {
		mystart = globalminID + rank * (v_per_pe + 1);
		myend = mystart + v_per_pe + 1;
	} else {
		mystart = globalminID + (rem * (v_per_pe + 1)) + ((rank - rem) * v_per_pe);
		myend = mystart + v_per_pe;
	}
	if (rank == size-1) myend = globalmaxID + 1;

	/* Sanity: Edges before splitting */
	// size_t ledges = edgelist.size();
	// size_t gedges; // = mxx::allreduce(ledges, mxx::sum<size_t>(), comm);
	// MPI_Allreduce(&ledges, &gedges, 1, MPI_UINT64_T, MPI_SUM, comm);
	// if (rank == 0) std::cout << "Before edges: " << gedges << std::endl;

	/* perform the shuffle operation */
	shuffle_edgelist(mystart, myend);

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
		assert(u >= mystart);
		assert(u < myend);
	}

	size_t local_e_size = edgelist.size();
	MPI_Allreduce(&local_e_size, &this->glob_m, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
}




template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::read_graph_from_file(const std::string& filename) {
	size_t rows, cols, nnz;
	char* filename_char = const_cast<char*>(filename.c_str());

	/* get the matrix size, and the number of edges/nnz in the matrix */
	get_dimensions(rows, cols, nnz, filename_char);

	/* now read the edge lists (read a bit extra and remove later) */
	read_and_put(filename_char);

	/* process edge lists - remove duplicates and self loops */
	process_edge_list();
}

// DistributedReader<uintV, tuple_type>::DistributedReader(Graph<uintV, tuple_type>& G, distribute_t dist)
//     : dist(dist),
//       edgelist(G.coo),
//       vertices(G.nodes),
//       start_vertices(G.nodeid_splits),
//       glob_n(G.glob_n),
//       glob_m(G.glob_m),
//       local_n(G.n),
//       local_m(G.m),
//       comm(mxx::comm(MPI_COMM_WORLD)) {

//     MPI_Comm_rank(MPI_COMM_WORLD, &rank);
//     MPI_Comm_size(MPI_COMM_WORLD, &size);
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::MPI_Read(const std::string& filename) {
// 	int rank, nprocs;
// 	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
// 	MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

// 	read_graph_from_file(filename);

// 	#if INPUTVERBOSE
// 		print_stuff("after distribution");
// 	#endif
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::get_dimensions(size_t &rows, size_t &cols, size_t &nnz, MPI_Offset &data_offset, const char* filename) {
// 	MPI_File file;

// 	MPI_File_open(MPI_COMM_WORLD, filename, MPI_MODE_RDONLY, MPI_INFO_NULL, &file);

// 	rows = cols = nnz = 0;
// 	if (rank == 0) {
// 		/* only accept a line as dim if it parses 3 integers. */
// 		const int HEADER_BUF_SIZE = 4096;
// 		char buf[HEADER_BUF_SIZE] = {};
// 		MPI_File_read_at(file, 0, buf, HEADER_BUF_SIZE, MPI_CHAR, MPI_STATUS_IGNORE);

// 		MPI_Offset pos = 0;
// 		while (pos < HEADER_BUF_SIZE) {
// 			MPI_Offset line_start = pos;
// 			/* advance pos to just past the '\n', track line_end before it */
// 			while (pos < HEADER_BUF_SIZE && buf[pos] != '\n') pos++;
// 			MPI_Offset line_end = pos; /* points at '\n' or HEADER_BUF_SIZE */
// 			if (pos < HEADER_BUF_SIZE) pos++; /* consume '\n' */

// 			/* strip trailing '\r' for \r\n files */
// 			if (line_end > line_start && buf[line_end - 1] == '\r') line_end--;

// 			if (buf[line_start] == '%') continue;

// 			if (line_end <= line_start) continue; /* skip blank lines */

// 			/* try to parse this line as "rows cols nnz" */
// 			std::string dim_line(buf + line_start, line_end - line_start);
// 			std::istringstream iss(dim_line);
// 			size_t r = 0, c = 0, n = 0;
// 			if ((iss >> r >> c >> n) && r > 0 && c > 0) {
// 				rows = r; cols = c; nnz = n;
// 				data_offset = pos; /* byte offset where actual data begins */
// 				break;
// 			}
// 		}
// 	}

// 	MPI_Bcast(&rows, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
// 	MPI_Bcast(&cols, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
// 	MPI_Bcast(&nnz, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
// 	MPI_Bcast(&data_offset, 1, MPI_LONG_LONG_INT, 0, MPI_COMM_WORLD);

// 	MPI_File_close(&file);

// 	if ((rows != cols) && (rank == 0)) {
// 		std::cerr << "Not a graph" << std::endl;
// 		std::cerr << "Rows: " << rows << ", Cols: " << cols << ", NNZ: " << nnz << std::endl;
// 		std::cerr << "Exiting..." << std::endl;
// 		exit(-1);
// 	}
// 	#if INPUTVERBOSE
// 		if (rank == 0) std::cout << "Rank: " << rank << " Rows: " << rows << ", Cols: " << cols << ", NNZ: " << nnz << std::endl;
// 		if (rank == 0) std::cout << "Data offset: " << data_offset << std::endl;
// 	#endif
// }


// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::read_and_put(char* filename, MPI_Offset data_offset) {
// 	/* get the overall size of the file */
// 	MPI_File file;
// 	MPI_File_open(MPI_COMM_WORLD, filename, MPI_MODE_RDONLY, MPI_INFO_NULL, &file);
// 	MPI_Offset filesize;
// 	MPI_File_get_size(file, &filesize);

// 	int64_t data_size = filesize - data_offset;
// 	int64_t block_size = data_size / size;
// 	int64_t start_idx = data_offset + rank * block_size;
// 	int64_t end_idx = (rank == size - 1) ? filesize : start_idx + block_size;
// 	if (rank < size - 1) {
// 		end_idx += READCHUNK; /* read extra and (hopefully not) regret later */
// 	}
// 	block_size = end_idx - start_idx;

// 	edgelist.reserve(block_size);

// 	char* buffer = new char[block_size + 1]; // +1 for null terminator
//     MPI_File_read_at(file, start_idx, buffer, block_size, MPI_CHAR, MPI_STATUS_IGNORE);
//     buffer[block_size] = '\0'; // Ensure null-termination
//     MPI_File_close(&file);

//     std::istringstream input_stream{std::string(buffer, block_size)};
//     delete[] buffer; 

// 	std::string line;

//     /* remove the all info after the last `\n` character to remove half read data */
//     std::string buffer_str = input_stream.str();
//     size_t last_idx = buffer_str.length() - 1;
//     while (last_idx > 0) {
//         if (buffer_str[last_idx] == '\n') {
//             input_stream.str(buffer_str.substr(0, last_idx + 1));
//             break;
//         }
//         last_idx--;
//     }

// 	/* other ranks start mid-file, skip partial lines at the beginning */
// 	if (rank != 0) {
// 		std::getline(input_stream, line);
// 	}

// 	while (std::getline(input_stream, line)) {
// 		std::istringstream line_stream(line);
// 		uintV u, v;
// 		if (line_stream >> u >> v) {
// 		edgelist.emplace_back(u, v); // store edges with zero-based indexing
// 		}
// 	}
// }

// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::shuffle_edgelist() {

// 	std::vector<std::vector<tuple_type>> sbuf_per_pe;
// 	sbuf_per_pe.resize(size);

// 	std::vector<tuple_type> sbuf;
// 	std::vector<tuple_type> rbuf;
  
// 	/* assign each edge inside it's correct destination processor sendbuffer */
// 	for (auto edge : edgelist) {
// 		int dst_pe = owner_pe(edge.first);
// 		sbuf_per_pe[dst_pe].push_back(edge);
// 	}

// 	/* initialize and fill sendcount array */
// 	std::vector<size_t> scount(size, 0);

//   size_t sbufsizeneeded = 0;
//   for (size_t i = 0; i < size; i++) {
//     scount[i] = sbuf_per_pe[i].size();
//     sbufsizeneeded += sbuf_per_pe[i].size();
//   }

// 	/* fill the final sendbuffer array */
//   sbuf.reserve(sbufsizeneeded);
//   for (size_t i = 0; i < size; i++) {
// 		std::sort(sbuf_per_pe[i].begin(), sbuf_per_pe[i].end(),
// 			[](const tuple_type &a, const tuple_type &b) {
// 				if (std::get<0>(a) != std::get<0>(b))
// 					return std::get<0>(a) < std::get<0>(b);
// 				return std::get<1>(a) < std::get<1>(b);
// 			});

//     for (size_t j = 0; j < sbuf_per_pe[i].size(); j++) {
//       sbuf.push_back(sbuf_per_pe[i][j]);
//     }
//     sbuf_per_pe[i].clear();
// 		sbuf_per_pe[i].shrink_to_fit();
//   }

// 	/* perform the manytomany operation now */
// 	edgelist = mxx::all2allv(sbuf, scount, comm);
// 	local_m = edgelist.size();
// }


// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::process_edge_list() {
// 	/* Get unique number of nodes in the whole graph */
// 	uintV minnodeID = INT32_MAX; 
// 	uintV maxnodeID = 0;

// 	/* make sure all elements are <small, large> looking tuple */
// 	for (auto& edge : edgelist) {
// 		uintV one = std::get<0>(edge);
// 		uintV two = std::get<1>(edge);

// 		uintV mn = std::min(one, two);
// 		uintV mx = std::max(one, two);

// 		std::get<0>(edge) = mn;
// 		std::get<1>(edge) = mx;

// 		minnodeID = std::min(mn, minnodeID);
// 		maxnodeID = std::max(mx, maxnodeID);
// 	}

// 	/* remove self-loop */
// 	edgelist.erase(std::remove_if(edgelist.begin(), edgelist.end(),
// 		[](const tuple_type& edge) {return std::get<0>(edge) == std::get<1>(edge);}), 
// 		edgelist.end()
// 	);

// 	/* NEW: make graph undirected here -- so we only sort once */
// 	std::vector<tuple_type> tmp;
// 	for (const auto& edge : edgelist) {
// 		uintV u = std::get<0>(edge);
// 		uintV v = std::get<1>(edge);
// 		tmp.emplace_back(v, u);
// 	}
// 	edgelist.insert(edgelist.end(), tmp.begin(), tmp.end());

// 	/* NEW Souvi : Each processor decides on it's start and end vertex that it owns */
// 	uintV globalminID = mxx::allreduce(minnodeID, mxx::min<uintV>(), comm);
// 	uintV globalmaxID = mxx::allreduce(maxnodeID, mxx::max<uintV>(), comm);
// 	this->glob_n = static_cast<size_t>(globalmaxID - globalminID + 1);

// 	/* Sanity: Edges before splitting */
// 	// size_t ledges = edgelist.size();
// 	// size_t gedges; // = mxx::allreduce(ledges, mxx::sum<size_t>(), comm);
// 	// MPI_Allreduce(&ledges, &gedges, 1, MPI_UINT64_T, MPI_SUM, comm);
// 	// if (rank == 0) std::cout << "Before edges: " << gedges << std::endl;

// 	/* perform the shuffle operation */
// 	shuffle_edgelist();

// 	/* Sanity: Edges after splitting */
// 	// ledges = edgelist.size();
// 	// MPI_Allreduce(&ledges, &gedges, 1, MPI_UINT64_T, MPI_SUM, comm);
// 	// if (rank == 0) std::cout << "After edges: " << gedges << std::endl;

// 	/* cleanup duplicate edges from the edgelist */
// 	std::sort(edgelist.begin(), edgelist.end(),
// 		[](const tuple_type &a, const tuple_type &b) {
// 		if (std::get<0>(a) != std::get<0>(b)) return std::get<0>(a) < std::get<0>(b);
// 		return std::get<1>(a) < std::get<1>(b);
// 	});	

// 	// Remove duplicates from edgelist in-place
// 	auto last = std::unique(edgelist.begin(), edgelist.end(),
// 		[](const tuple_type& a, const tuple_type& b) {
// 			return a == b;
// 		});
// 	edgelist.erase(last, edgelist.end());
// 	edgelist.shrink_to_fit();

// 	print_stuff("Right after process edge list");

// 	/* SANITY */
// 	for (auto &edge : edgelist) {
// 		uintV u = std::get<0>(edge);
// 	}

// 	size_t local_e_size = edgelist.size();
// 	MPI_Allreduce(&local_e_size, &this->glob_m, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);

// 	this->local_m = edgelist.size();
	
// 	size_t localV = 1;
// 	uintV lastu = edgelist[0].first;
// 	for (auto &p : edgelist) {
// 		if (p.first != lastu) {
// 			localV++;
// 			lastu = p.first;
// 		}
// 	}

// 	this->local_n = localV;
// }


// template <typename uintV, typename tuple_type>
// void DistributedReader<uintV, tuple_type>::read_graph_from_file(const std::string& filename) {
// 	size_t rows, cols, nnz;
// 	MPI_Offset data_offset = 0;
// 	char* filename_char = const_cast<char*>(filename.c_str());

// 	/* get the matrix size and the byte offset where actual data begins */
// 	get_dimensions(rows, cols, nnz, data_offset, filename_char);

// 	/* now read the edge lists (read a bit extra and remove later) */
// 	read_and_put(filename_char, data_offset);

// 	/* process edge lists - remove duplicates and self loops */
// 	process_edge_list();
// }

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



template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::degree_based_partitioning(std::vector<tuple_type> &old2newID){
	if (local_m == 0) {
		std::cerr << "Graph TOO SMALL for these many PROCs. " << std::endl;
		exit(-1);
	}

	std::vector<tuple_type> degrees_before; 
	std::vector<tuple_type> deghist_before; 
	std::vector<tuple_type> degrees_after; 
	std::vector<tuple_type> deghist_after; 

	/* Stats before repartitionging */
	sort_pairs_L2HF(edgelist);
	compute_degree(degrees_before);
	compute_degree_histogram(degrees_before, deghist_before);
	print_load_imbalance();

	/* Call the graph repartitioning operation on COO graph */
	repartition_graph(degrees_before, old2newID);

	/* Stats after repartitionging */
	sort_pairs_L2HF(edgelist);
	compute_degree(degrees_after);
	compute_degree_histogram(degrees_after, deghist_after);
	print_load_imbalance();

	/* print the degree histogram before and after repartitioning */
	compare_degree_distribution(deghist_before, deghist_after);

	/* make sure the old2newID is sorted by oldId right now */
	sort_pairs_L2HF(old2newID);

	MPI_Barrier(MPI_COMM_WORLD);
	unsigned long long local_size = edgelist.size();
	unsigned long long global_size = 0;
	MPI_Allreduce(&local_size, &global_size, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
}

/***********************************************************************/
template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::sort_pairs_H2LF(std::vector<tuple_type> &vec) {
	std::sort(vec.begin(), vec.end(),
		[](const tuple_type& a, const tuple_type& b) {
			return std::get<0>(a) > std::get<0>(b);
	});
}

/* sort a vector of pair from low to high using its .first values*/
template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::sort_pairs_L2HF(std::vector<tuple_type> &vec) {
	std::sort(vec.begin(), vec.end(),
		[](const tuple_type& a, const tuple_type& b) {
			return std::get<0>(a) < std::get<0>(b);
	});
}

/* sort a vector of pair from high to low using its .second valuse */
template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::sort_pairs_H2LS(std::vector<tuple_type> &vec) {
	std::sort(vec.begin(), vec.end(),
		[](const tuple_type& a, const tuple_type& b) {
			return std::get<1>(a) > std::get<1>(b);
	});
}

/* sort a vector of pair from high to low using its .second valuse */
template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::sort_pairs_L2HS(std::vector<tuple_type> &vec) {
	std::sort(vec.begin(), vec.end(),
		[](const tuple_type& a, const tuple_type& b) {
			return std::get<1>(a) < std::get<1>(b);
	});
}
/***********************************************************************/
template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::compute_degree(std::vector<tuple_type> &deg) {
	/* compute the degree of each locally stored vertex using (elem.first) */
	uintV curr_vtx = std::get<0>(edgelist[0]);
	uintV curr_vtx_deg = 0;

	deg.reserve(edgelist.size());
	for (const auto& elem : edgelist) {
		if (std::get<0>(elem) == curr_vtx) {
			curr_vtx_deg++;
		} else {
			deg.emplace_back(curr_vtx, curr_vtx_deg);
			curr_vtx = std::get<0>(elem);
			curr_vtx_deg = 1;
		}
	}
	deg.emplace_back(curr_vtx, curr_vtx_deg);
	deg.shrink_to_fit();
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::compute_degree_histogram(std::vector<tuple_type> &deg, std::vector<tuple_type> &deghist) {
	std::vector<tuple_type> localdeg = deg;

	sort_pairs_L2HS(localdeg);
	/* for each localdeg element with the same .second element, sum their .first and put it in deghist */
	deghist.reserve(localdeg.size());
	/* .first == degree, .second = count */
	tuple_type curr{std::get<1>(localdeg[0]), 0}; 
	for (const auto& elem : localdeg) {
		if (std::get<1>(elem) == std::get<0>(curr)) {
			std::get<1>(curr)++;
		} else {
			deghist.push_back(curr);
			std::get<0>(curr) = std::get<1>(elem);
			std::get<1>(curr) = 1;
		}
	}
	deghist.push_back(curr);
	deghist.shrink_to_fit();

	/* Gather the deghist arrays to PE 0 */
	std::vector<tuple_type> all_deghist = mxx::gatherv(deghist, 0, comm);

	/* now merge the deghist information into a final global histogram on PE 0 */
	if(rank == 0){
		/* sort the globally accumulated results using low to high degree (.first) */
		sort_pairs_L2HF(all_deghist);

		std::vector<tuple_type> tmp;
		tmp.reserve(all_deghist.size());
		/* merge the deghist information into the final global histogram */
		tuple_type curr{std::get<0>(all_deghist[0]), 0};
		for (const auto& elem : all_deghist) {
			if (std::get<0>(elem) == std::get<0>(curr)) {
				std::get<1>(curr) += std::get<1>(elem);
			} else {
				tmp.push_back(curr);
				std::get<0>(curr) = std::get<0>(elem);
				std::get<1>(curr) = std::get<1>(elem);
			}
		}
		tmp.push_back(curr);
		tmp.shrink_to_fit();

		deghist.swap(tmp); //now global hist is in rank 0
	}
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::print_load_imbalance() {
	uintV local_load = edgelist.size();
	uintV global_load = 0;
	mxx::datatype mpi_uintV = mxx::get_datatype<uintV>();
	MPI_Allreduce(&local_load, &global_load, 1, mpi_uintV.type(), MPI_SUM, comm);

	double avg_load = static_cast<double>(global_load) / size;

	uintV max_load = 0;
	MPI_Allreduce(&local_load, &max_load, 1, mpi_uintV.type(), MPI_MAX, comm);
	double load_imbalance = static_cast<double>(max_load) / avg_load;

	if (rank == 0) {
		std::cout << "Global edges: " << global_load << " || ";
		std::cout << "Max edges: " << max_load << " || ";
		std::cout << "Load imbalance (max/avg): " << load_imbalance << std::endl;
	}
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::compare_degree_distribution(std::vector<tuple_type> &before,
		std::vector<tuple_type> &after) {
	if (rank == 0) {
		assert(before.size() > 0);
		assert(after.size() > 0);
		if (before.size() != after.size()) {
			std::cerr << "Degree distribution size mismatch: before=" << before.size() << ", after=" << after.size() << std::endl;
			throw std::runtime_error("Degree distribution size mismatch");
		}
		for (size_t i = 0; i < before.size(); ++i) {
			if (before[i] != after[i]) {
				std::cerr << "Degree distribution mismatch at index " << i << ": before=("
					<< std::get<0>(before[i]) << "," << std::get<1>(before[i]) << "), after=("
					<< std::get<0>(after[i]) << "," << std::get<1>(after[i]) << ")" << std::endl;
				throw std::runtime_error("Degree distribution mismatch");
			}
		}
	}
}

/********************************************************************/
template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::repartition_graph(std::vector<tuple_type> &senddeg, std::vector<tuple_type> &old2newID) {
	/* redistribute degree array elements such that sum of local second.pair after 
	distribution is roughly global_wt / dcomm.nsize_*/
	std::vector<tuple_type> recvdeg;
	equally_redistribute(senddeg, recvdeg);

	/* using senddeg and recvdeg information, perform the final shuffle of the coo */
	shuffle_coo(senddeg, recvdeg);


	/* relabel graph */
	relabel_graph(old2newID);

	/* update dcomm to correctly represent the new graph partitioning */
	update_communicator();
}

template <typename uintV, typename tuple_type>
tuple_type DistributedReader<uintV, tuple_type>::key_val_pair_bsearch(std::vector<tuple_type> &vec, uintV key) {
	auto it = std::lower_bound(vec.begin(), vec.end(), key,
		[](const tuple_type& a, const uintV& b) { return std::get<0>(a) < b;});

	if (it != vec.end() && std::get<0>(*it) == key) {
		return *it;
	} else {
		return std::make_pair(-1, -1); // Not found
	}
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::equally_redistribute(std::vector<tuple_type> &oldv,
	std::vector<tuple_type> &newv) {
	/* sort the oldv array in decreasing order of degree (oldv.second) */
	sort_pairs_H2LS(oldv);
	/* Souvi: this kinda works, ideally we need a sorting here for perfect round-robin */

	/* prepare the sendcounts array accordingly */
	std::vector<size_t> sendcounts(size, 0);
	size_t items_per_rank = static_cast<size_t>(oldv.size()) / size;
	size_t remainder = static_cast<size_t>(oldv.size()) % size;
	for (size_t i = 0; i < size; i++) {
			sendcounts[i] = items_per_rank + (i < remainder ? 1 : 0);
	}

	/* call the custom many2many function */
	// dcomm.many2many<tuple_type>(oldv, sendcounts, newv);
	newv = mxx::all2allv(oldv, sendcounts, comm);

	/* reverse sort newv once more just to make sure things are highest to lowest */
	sort_pairs_H2LS(newv);

	/* allocate item to different processors in round robin fashion */
	/* also prepare the secondcount array simultaneously */
	sendcounts.assign(size, 0);
	std::vector<tuple_type> tmp_u(newv.size()); /* using this for sorting, then will receive here */

	for (size_t i = 0; i < newv.size(); i++) {
		tmp_u[i] = newv[i];
		std::get<1>(tmp_u[i]) = static_cast<uintV>(i % size);
		sendcounts[std::get<1>(tmp_u[i])]++;
	}

	/* sort the new items according to the PE's I'll send them to (elem.second) */
	sort_pairs_L2HS(tmp_u);

	/* Now, add the real .second values from tmp_u array (n log n) complexity */
	sort_pairs_L2HF(newv);  /* sort newv based on .first values */

	for (auto &elem : tmp_u) {
		uintV key = std::get<0>(elem);
		tuple_type val = key_val_pair_bsearch(newv, key);
		std::get<1>(elem) = std::get<1>(val);
	}

	/* time for another many2many */
	// dcomm.many2many<tuple_type>(tmp_u, sendcounts, newv);
	newv = mxx::all2allv(tmp_u, sendcounts, comm);

}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::shuffle_coo(std::vector<tuple_type> &sdeg, 
	std::vector<tuple_type> &rdeg) {
	std::vector<tuple_type> spe;
	get_send_pe_from_recv_deg(spe, rdeg);

	/* initialize scount, and sptr vectors */
	std::vector<size_t> scounts(size, 0);
	std::vector<uintV> sptr(size, 0);

	/* prepare the send vector */
	sort_pairs_L2HF(spe); /* sort spe based on .first values */
	sort_pairs_L2HF(sdeg); /* sort sdeg based on .first values */

	/* make sure the .first item is exactly same in spe and sdeg */
	for (int i = 0; i < spe.size(); i++) {
			if (std::get<0>(spe[i]) != std::get<0>(sdeg[i])) {
					std::cout << "FATAL ERROR: sendpe and sdeg don't match in size or values " << std::endl;
					MPI_Abort(MPI_COMM_WORLD, -1);
			}
	}

	for (size_t i = 0; i < sdeg.size(); i++) {
			int pe = std::get<1>(spe[i]);
			scounts[pe] += std::get<1>(sdeg[i]);
	}

	/* prepare the sptr to correctly point towards the index allocated for each processor */
	for (int i = 1; i < size; i++) {
			sptr[i] = sptr[i - 1] + scounts[i - 1];
	}

	/* Make sure spe is sorted low to high using .first before any binary search */
	sort_pairs_L2HF(spe);

	/* initialize and allocate memory for tmpbuf properly */ /* MEM !! */
	std::vector<tuple_type> tmpbuf(edgelist.size());
	uintV curr_u = std::get<0>(edgelist[0]);
	int currpe = std::get<1>(key_val_pair_bsearch(spe, curr_u));

	for (tuple_type elem : edgelist) {
		uintV u = std::get<0>(elem);
		if (u == curr_u) {
			tmpbuf[sptr[currpe]] = elem;
			sptr[currpe]++;
		} else {
			curr_u = u;
			currpe = std::get<1>(key_val_pair_bsearch(spe, curr_u));
			// if (currpe < 0) std::cout << "WTH !!" << std::endl;
			tmpbuf[sptr[currpe]] = elem;
			sptr[currpe]++;
		}
	}

	/* to save memory: edgelist now will point towards tmpbuf and release it's original memory */
	edgelist.swap(tmpbuf);
	tmpbuf.clear();
	tmpbuf.shrink_to_fit();

	/* allocate enough space using recvdeg array for receive buffer */
	std::vector<tuple_type> recvedgelist;

	/* call the many2many function */
	// dcomm.many2many<tuple_type>(edgelist, scounts, recvedgelist);
	recvedgelist = mxx::all2allv(edgelist, scounts, comm);

	/* make edgelist point to recvedgelist and vice versa */
	edgelist.swap(recvedgelist);
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::get_send_pe_from_recv_deg(std::vector<tuple_type> &sendpe, std::vector<tuple_type> &recvdeg) {
	/* Each PE knows which vertices to receive, but doesn't know what all to send to which PE */

	/* get the owner processor info in tmpbuf (recvbuf) */
	std::vector<tuple_type> tmpbuf = recvdeg;
	for (uintV i = 0; i < recvdeg.size(); i++) {
		// int pe = dcomm.idx2rank(recvdeg[i].first);
		std::get<1>(tmpbuf[i]) = PE(std::get<0>(recvdeg[i])); /* now it points to the PE to send the request to */
	}

	/* sort it by PE in tmpbuf */
	sort_pairs_L2HS(tmpbuf);

	/* exchange tmpbuf info with relevant Processors to know what all I'll send to whom */
	std::vector<size_t> tmpbuf_scounts(size, 0);
	for (const auto& elem : tmpbuf) {
		tmpbuf_scounts[std::get<1>(elem)]++;
	}

	/* now that scounts is built, make .second all my rank, so I can get back the info */
	for (auto &elem : tmpbuf) std::get<1>(elem) = static_cast<uintV>(rank);

	/* perform the many2many operation to get the prelim info of sendbuf */
	//   dcomm.many2many<tuple_type>(tmpbuf, tmpbuf_scounts, sendpe);
	sendpe = mxx::all2allv(tmpbuf, tmpbuf_scounts, comm);
}

/* change coo.second / vertex v of (u,v) if it is a hit in my idmap */
template <typename uintV, typename tuple_type>
uintV DistributedReader<uintV, tuple_type>::change_v_item(uintV oldquery, const std::vector<tuple_type> &idmap, int8_t* sign_ptr) {
  /* Note: idmap must be already sorted w.r.t .oldid parameter */
  /* This is very important */
	if (*sign_ptr < 0){
		/* find the corresponding new ID in the idmap */
		auto it = std::lower_bound(idmap.begin(), idmap.end(), oldquery, 
		[](const tuple_type& entry, uintV value) {
			return std::get<0>(entry) < value;
		});

		/* if match found, return the new ID */
		if (it != idmap.end() && std::get<0>(*it) == oldquery){
			*sign_ptr = 1; /* mark it as changed */
			uintV newquery = std::get<1>(*it);
			// if (newquery == 6338) std::cout << "PE: "<< rank << " | old: " << oldquery << " -> new: " << newquery << std::endl;
			return newquery;

		}
	}

  return oldquery;
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::send_right(std::vector<tuple_type> &data) {
	mxx::datatype mpi_type = mxx::get_datatype<tuple_type>();

	int nextpe = (rank + 1) % size;
	int prvpe = (rank - 1 + size) % size;

	int32_t sendsize = data.size();
	int32_t recvsize = 0;

	/* communicate the size of data to send with next */
	MPI_Request size_req;
	MPI_Isend(&sendsize, 1, MPI_INT32_T, nextpe, 0, comm, &size_req);
	MPI_Recv(&recvsize, 1, MPI_INT32_T, prvpe, 0, comm, MPI_STATUS_IGNORE);
	MPI_Wait(&size_req, MPI_STATUS_IGNORE);

	/* allocate buffer for received data */
	std::vector<tuple_type> recvbuf(recvsize);

	/* perform the final communication */
	MPI_Request data_req;
	MPI_Isend(data.data(), sendsize, mpi_type.type(), nextpe, 0, comm, &data_req);
	MPI_Recv(recvbuf.data(), recvsize, mpi_type.type(), prvpe, 0, comm, MPI_STATUS_IGNORE);
	MPI_Wait(&data_req, MPI_STATUS_IGNORE);

	/* exchange data and recvbuf objects */
	data.swap(recvbuf);
	recvbuf.clear();
	recvbuf.shrink_to_fit();
	data.shrink_to_fit(); 
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::relabel_graph( std::vector<tuple_type> &idmap) {
	/* Get total number of unique u vertices (edgelist.first) stored locally */
	sort_pairs_L2HF(edgelist);

	uintV curr_u = std::get<0>(edgelist[0]);
	uintV unique_u = 1;
	for (auto &elem : edgelist) {
		if (std::get<0>(elem) != curr_u) {
			curr_u = std::get<0>(elem);
			unique_u++;
		}
	}

	/* exclusive prefix sum unique_u and store output in starting_uid */
	uintV starting_uid = 0;
	mxx::datatype mpi_uintV = mxx::get_datatype<uintV>();
	MPI_Exscan(&unique_u, &starting_uid, 1, mpi_uintV.type(), MPI_SUM, comm);

	idmap.resize(unique_u);
	uintV curr_idx = 0;
	uintV curr_new_id = starting_uid;
	idmap[curr_idx] = {std::get<0>(edgelist[0]), curr_new_id};

	/* change the .first / _u ID of {u,v} pairs from old IDs to new IDs */

	for (auto& elem : edgelist) {
		if (std::get<0>(elem) != std::get<0>(idmap[curr_idx])) {
			curr_idx++;
			curr_new_id++;
			if(curr_idx >= unique_u) std::cout << "SMTH IS WRONG " << std::endl;
			idmap[curr_idx] = {std::get<0>(elem), curr_new_id};
		}
		std::get<0>(elem) = std::get<1>(idmap[curr_idx]);
	}

	/* updated vector keeps track of which v IDs got updated to newID already  */
	std::vector<int8_t> updated(edgelist.size(), -1); 

	/* Now we deal witwh the _v IDs since we don't own them all */

	/* First sort the idmaps w.r.t old_values (.first is old) */
	sort_pairs_L2HF(idmap);

	for (int32_t i = 0; i < size; i++) {
		/* right shift the idmap vector */
		send_right(idmap);

		/* oldID -> newID for all vertices whose IDMAP stored in current idmap */
		for (size_t idx = 0; idx < edgelist.size(); ++idx) {
			// std::get<1>(edgelist[idx]) = change_v_item(std::get<1>(edgelist[idx]), idmap, &(updated[idx]));
			edgelist[idx].second = change_v_item(edgelist[idx].second, idmap, &(updated[idx]));
		}

	}
}

template <typename uintV, typename tuple_type>
void DistributedReader<uintV, tuple_type>::update_communicator(){
	std::sort(edgelist.begin(), edgelist.end(), [](const tuple_type& a, const tuple_type& b) {
		if (std::get<0>(a) != std::get<0>(b))
			return std::get<0>(a) < std::get<0>(b);
		return std::get<1>(a) < std::get<1>(b);
	});

	/* make it one index */
	for(size_t i = 0; i < edgelist.size(); i++){
		edgelist[i].first++;
		edgelist[i].second++;
	}

    local_m = edgelist.size();
	uintV max_val_in_curr_PE = edgelist.back().first;

	start_vertices.clear();
	start_vertices.resize(size + 1, 0);
    /* curr_pe will put start_vertices[curr_pe+1] = maxval+1 */
    start_vertices[rank + 1] = static_cast<uintV>(max_val_in_curr_PE + 1);
	

    /* perform AlltoAllsum on start_vertices so all the processors know the final distribution */
    mxx::datatype mpi_uintV = mxx::get_datatype<uintV>();
    MPI_Allreduce(MPI_IN_PLACE, start_vertices.data(), start_vertices.size(), mpi_uintV.type(), MPI_SUM, comm);
	start_vertices[0] = 1; 	/* make it one index */
}


// template class DistributedReader<uint32_t, std::tuple<uint32_t, uint32_t>>;
// template class DistributedReader<uint64_t, std::tuple<uint64_t, uint64_t>>;
template class DistributedReader<uint32_t, std::pair<uint32_t, uint32_t>>;
template class DistributedReader<uint64_t, std::pair<uint64_t, uint64_t>>;