#include "distgraph.h"
#include "distreader.h" 

template <typename uintV, typename tuple_type>
Graph<uintV, tuple_type>::Graph() : comm(MPI_COMM_WORLD) {
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &commsize);
}

template <typename uintV, typename tuple_type>
Graph<uintV, tuple_type>::Graph(MPI_Comm comm) : comm(comm) {
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &commsize);
}

template <typename uintV, typename tuple_type>
void Graph<uintV, tuple_type>::read(const std::string& orig_file) {
    /* read coo */
    DistributedReader<uintV, tuple_type> reader(*this, BLOCKEDGE);
    reader.MPI_Read(orig_file);

    if (this->coo.empty()) {
        std::cout << "Input edgelist is empty!!" << std::endl;
        return;
    }

    std::vector<tuple_type> old2newID; 
    reader.degree_based_partitioning(old2newID);
    if (this->coo.size() == 0 || this->coo.empty()) {
        std::cout << "Input edgelist is empty!!" << std::endl;
        return;
    }
	std::sort(coo.begin(), coo.end(), [](const tuple_type& a, const tuple_type& b) {
		if (std::get<0>(a) != std::get<0>(b))
			return std::get<0>(a) < std::get<0>(b);
		return std::get<1>(a) < std::get<1>(b);
	});


    build_csr();
}

template <typename uintV, typename tuple_type>
void Graph<uintV, tuple_type>::build_csr() {
    if (this->coo.empty()) return;
    assert(coo.size() == m);

    this->nodes.reserve(this->m);
    this->offsets.reserve(this->m + 1);
    this->edges.reserve(this->m);    

    uintV prev_node = std::get<0>(this->coo.front());
    
    this->nodes.emplace_back(prev_node);
    this->offsets.emplace_back(0);
    for (size_t j = 0; j < this->m; j++) {
        const auto& [node, nbr] = this->coo[j];
        this->edges.emplace_back(nbr);
        if (node != prev_node) {
            this->nodes.emplace_back(node);
            this->offsets.emplace_back(j);
            prev_node = node;
        }
    }
    this->offsets.emplace_back(this->m);

    this->nodes.shrink_to_fit();
    this->offsets.shrink_to_fit();

    this->n = nodes.size();
    assert(offsets.size() == this->n + 1);

    this->degrees.resize(this->n);
    for (size_t i = 0; i < this->n; i++) {
        this->degrees[i] = this->offsets[i + 1] - this->offsets[i];
    }

    MPI_Allreduce(&this->n, &this->glob_n, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, this->comm);
}


template <typename uintV, typename tuple_type>
void Graph<uintV, tuple_type>::print_summary(int print_rank) {
    unsigned long long min_m, max_m, sum_m;
    double mean_m, std_m;

    MPI_Allreduce(&this->m, &min_m, 1, MPI_UNSIGNED_LONG_LONG, MPI_MIN, this->comm);
    MPI_Allreduce(&this->m, &max_m, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX, this->comm);
    MPI_Allreduce(&this->m, &sum_m, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, this->comm);

    mean_m = static_cast<double>(sum_m) / commsize;

    // standard deviation
    double local_diff = static_cast<double>(this->m) - mean_m;
    double local_diff_sq = local_diff * local_diff;
    double sum_diff_sq;
    MPI_Allreduce(&local_diff_sq, &sum_diff_sq, 1, MPI_DOUBLE, MPI_SUM, this->comm);
    std_m = sqrt(sum_diff_sq / commsize);

    if(rank == print_rank){
        std::cout << "Graph distribution summary: " << std::endl;
        // std::cout << "MPI_Comm comm: " << comm << std::endl;
        std::cout << "commsize: " << commsize << std::endl;
        // std::cout << "rank: " << rank << std::endl;
        // std::cout << "m: " << m << std::endl;
        std::cout << "glob_m: " << glob_m << std::endl;
        // std::cout << "n: " << n << std::endl;
        std::cout << "glob_n: " << glob_n << std::endl;
        // std::cout << "coo size: " << coo.size()<< std::endl;
        // std::cout << "nodeid_splits size: " << nodeid_splits.size()<< std::endl;
        // std::cout << "nodes size: " << nodes.size()<< std::endl;
        // std::cout << "degrees size: " << degrees.size()<< std::endl;
        // std::cout << "offsets size: " << offsets.size()<< std::endl;
        // std::cout << "edges size: " << edges.size()<< std::endl;
        std::cout << "Edge distribution across ranks:" << std::endl;
        std::cout << "  Min edges: " << min_m << std::endl;
        std::cout << "  Max edges: " << max_m << std::endl;
        std::cout << "  Mean edges: " << mean_m << std::endl;
        std::cout << "  Std deviation: " << std_m << std::endl;
        std::cout << "********************************" << std::endl;
    }
}
template class Graph<uint32_t, std::pair<uint32_t, uint32_t>>;
template class Graph<uint64_t, std::pair<uint64_t, uint64_t>>;