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

	/* perform the shuffle operation */
	shuffle_edgelist();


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

template class DistributedReader<uint32_t, std::pair<uint32_t, uint32_t>>;
template class DistributedReader<uint64_t, std::pair<uint64_t, uint64_t>>;