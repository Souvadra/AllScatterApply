#include <benchmark/util.hpp>
#include <rmat/generators/select.hpp>
#include <rmat/graph_generator.hpp>
#include <rmat/parallel_do.hpp>
#include <rmat/rmat.hpp>
#include <rmat/timer.hpp>

#include <tlx/cmdline_parser.hpp>
#include <tlx/logger.hpp>

#include <mpi.h>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <unistd.h>
#include <vector>
#include <algorithm>
#include <fstream>
#include <chrono>

#include "mxx/samplesort.hpp"
#include "mxx/comm.hpp"
#include "mxx/partition.hpp"
#include "mxx/shift.hpp"
#include "mxx/distribution.hpp"

// define a comparator for std::pair<T, T>
template <typename T>
auto cmp1 = [](const std::pair<T, T> &x, const std::pair<T, T> &y)
{
  if (x.first != y.first)
    return x.first < y.first;
  return x.second < y.second;
};

class parser_t
{
public:
  size_t logn = 20;
  size_t logcc = 4; // log of the number of connected components
  size_t edges = 10000000;
  double par_a = 0.57;
  double par_b = 0.19;
  double par_c = 0.19;
  size_t seed = 3636192443;
  int max_depth = 9;
  size_t block_size = 65536;
  std::string output_file = "rmat_graph.txt";
  int num_threads = 1;
  bool gather_output = false;

  void parse(int argc, char *argv[])
  {
    tlx::CmdlineParser cp;
    cp.add_param_size_t("logn", logn, "log of number of vertices (example: 20)");
    cp.add_param_size_t("logcc", logcc, "log of number of connected components (example: 4)");
    cp.add_param_size_t("edges", edges, "number of edges per vertex (avg.) (example: 16)");
    cp.add_param_double("a", par_a, "RMAT parameter a (example: 0.57)");
    cp.add_param_double("b", par_b, "RMAT parameter b (example: 0.19)");
    cp.add_param_double("c", par_c, "RMAT parameter c (example: 0.19)");
    cp.add_param_size_t("seed", seed, "random seed (example: 3636192443)");
    cp.add_param_int("depth", max_depth, "table depth (example: 9)");
    cp.add_param_size_t("blocksize", block_size, "block size for parallelisation (example: 65536)");
    cp.add_param_string("output", output_file, "output file (example: rmat_graph.txt)");
    cp.add_param_int("threads", num_threads, "number of threads per MPI rank (example: 1)");
    cp.add_flag("gather", gather_output, "gather all edges to rank 0 for output (example: false)");

    if (!cp.process(argc, argv))
    {
      std::cerr << "Error processing command line arguments." << std::endl;
      exit(-1);
    }
  }

  void print_config(int size) const
  {
    std::cout << "Generating RMAT graph with parameters:" << std::endl;
    std::cout << "  MPI processes: " << size << std::endl;
    std::cout << "  Threads per process: " << num_threads << std::endl;
    std::cout << "  Vertices: 2^" << logn << " = " << (1ULL << logn) << std::endl;
    std::cout << "  Connected components: 2^" << logcc << " = " << (1ULL << logcc) << std::endl;
    std::cout << "  Total edges: " << edges << std::endl;
    std::cout << "  Parameters: a=" << par_a << ", b=" << par_b << ", c=" << par_c << std::endl;
    std::cout << "  Seed: " << seed << std::endl;
    std::cout << "  Depth: " << max_depth << std::endl;
    std::cout << "  Block size: " << block_size << std::endl;
    std::cout << "  Gather output: " << (gather_output ? "true" : "false") << std::endl;
    if (!gather_output)
    {
      std::cout << "  Output files: " << output_file << ".rank_<rank>" << std::endl;
    }
    else
    {
      std::cout << "  Output file: " << output_file << std::endl;
    }
  }
};

class generator_t
{
public:
  int max_depth;
  size_t logn;
  size_t logcc;
  double par_a, par_b, par_c;
  size_t seed;
  size_t block_size;
  std::string output_file;
  int num_threads;
  int rank, size; // for MPI

  generator_t(size_t logn_, size_t logcc_, double a_, double b_, double c_,
              size_t seed_, int max_depth_, size_t block_size_,
              const std::string &output_file_, int num_threads_,
              int rank_, int size_)
  {
    logn = logn_;   // log of the number of vertices
    logcc = logcc_; // log of the number of connected components
    par_a = a_;
    par_b = b_;
    par_c = c_;
    seed = seed_;
    max_depth = max_depth_;
    block_size = block_size_; // is it really required ?
    output_file = output_file_;
    num_threads = num_threads_; // threads inside each MPI rank, in case I need it
    rank = rank_;
    size = size_;

    /* readjust rmat library's logn for generating at least 2^logcc connected components */
    logn -= logcc;
  }

  template <typename T>
  void generate_edges_of_one_cc(size_t count, std::vector<std::pair<T, T>> &edges)
  {
    using RNG = rmat::generators::select_t;
    using rmat_t = rmat::rmat<false>; // No scrambling for reproducibility

    RNG rng(seed + rank * 1000000); // Unique seed for each rank
    rmat_t r(rng, logn, par_a, par_b, par_c);
    r.init(max_depth);

    edges.reserve(count);
    r.get_edges([&edges](T src, T dst)
                { edges.emplace_back(src, dst); }, count, rng);
  }

  template <typename T>
  void generate_edges(size_t totalcount, std::vector<std::pair<T, T>> &edges)
  {
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    rmat::init_threads(num_threads);

    size_t count_per_cc = totalcount / (1ULL << logcc);
    size_t vertex_offset = 0;

    for (size_t i = 0; i < (1ULL << logcc); ++i)
    {
      std::vector<std::pair<T, T>> edges_of_one_cc;
      generate_edges_of_one_cc(count_per_cc, edges_of_one_cc);

      for (auto &edge : edges_of_one_cc)
      {
        edge.first += vertex_offset;
        edge.second += vertex_offset;
      }

      T mvert = 0;
      for (const auto &edge : edges_of_one_cc) {
        mvert = std::max(mvert, std::max(edge.first, edge.second));
      }

      uint64_t local_vmax = static_cast<uint64_t>(mvert);
      uint64_t global_vmax = 0;
      MPI_Allreduce(&local_vmax, &global_vmax, 1, MPI_UINT64_T, MPI_MAX, MPI_COMM_WORLD);
      vertex_offset = global_vmax + 1;
      
      edges.insert(edges.end(), edges_of_one_cc.begin(), edges_of_one_cc.end());

      seed += 10000;
    }
  }

  ~generator_t()
  {
    rmat::release_threads();
  }
};

void print_timestat(int rank, int size, double time)
{
  double max_time, min_time, avg_time;
  MPI_Reduce(&time, &max_time, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
  MPI_Reduce(&time, &min_time, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
  MPI_Reduce(&time, &avg_time, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

  if (rank == 0)
  {
    avg_time /= size;
    double load_imbalance = ((max_time - min_time) / avg_time) * 100.0;
    std::cout << "Timing statistics:" << std::endl;
    std::cout << "  Max time: " << max_time << " s" << std::endl;
    std::cout << "  Min time: " << min_time << " s" << std::endl;
    std::cout << "  Avg time: " << avg_time << " s" << std::endl;
    std::cout << "  Load imbalance: " << load_imbalance << "%" << std::endl;
  }
}

template <typename T>
void remove_duplicates(std::vector<std::pair<T, T>> &edgelist)
{
  mxx::comm comm(MPI_COMM_WORLD);
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);

  /* make sure all elements are <small, large> looking tuple */
  for (auto &edge : edgelist)
  {
    T one = edge.first;
    T two = edge.second;
    edge.first = std::min(one, two);
    edge.second = std::max(one, two);
  }

  /* remove self referencing tuples */
  edgelist.erase(std::remove_if(edgelist.begin(), edgelist.end(),
                                [](const std::pair<T, T> &edge)
                                { return edge.first == edge.second; }),
                 edgelist.end());

  /* sort edgelist vector using mxx samplesort */
  mxx::impl::samplesort(edgelist.begin(), edgelist.end(), cmp1<T>, comm);

  /* time to remove any redundant tuples */
  edgelist.erase(std::unique(edgelist.begin(), edgelist.end(),
                             [](const std::pair<T, T> &a, const std::pair<T, T> &b)
                             {
                               return ((std::get<0>(a) == std::get<0>(b)) && (std::get<1>(a) == std::get<1>(b)));
                             }),
                 edgelist.end());

  std::pair<T, T> lrecv, rsend;
  lrecv = rsend = std::make_pair(-1, -1);

  rsend = edgelist.back();
  mxx::right_shift(&rsend, 1, &lrecv, comm);

  /* every processor removes the edge received from left (lrecv) from the edgelist */
  if (rank > 0)
  {
    edgelist.erase(std::remove(edgelist.begin(), edgelist.end(), lrecv), edgelist.end());
  }

  edgelist.shrink_to_fit();
}

template <typename T>
void write_to_file(std::vector<std::pair<T, T>> &edgelist, const std::string &output_file)
{
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  /* Use MPI File I/O for collective writing */
  MPI_File fh;
  MPI_Status status;

  // Open file collectively
  int result = MPI_File_open(MPI_COMM_WORLD, output_file.c_str(),
                             MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh);

  if (result != MPI_SUCCESS)
  {
    char error_string[MPI_MAX_ERROR_STRING];
    int length_of_error_string;
    MPI_Error_string(result, error_string, &length_of_error_string);
    std::cerr << "Rank " << rank << " Error opening file " << output_file
              << ": " << error_string << std::endl;
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
  }

  /* Calculate total edges and vertices */
  uint64_t localE = edgelist.size();
  uint64_t totalE = 0;
  MPI_Allreduce(&localE, &totalE, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);

  uint64_t localV = 0;
  for (const auto &edge : edgelist)
  {
    localV = std::max(
        localV,
        std::max(static_cast<uint64_t>(edge.first), static_cast<uint64_t>(edge.second)));
  }
  uint64_t totalV = 0;
  MPI_Allreduce(&localV, &totalV, 1, MPI_UINT64_T, MPI_MAX, MPI_COMM_WORLD);
  totalV++; // Increment to account for 0-based indexing

  /* PE 0 needs to write the header string: |V| |V| |E| */
  std::string header = std::to_string(totalV) + " " +
                       std::to_string(totalV) + " " +
                       std::to_string(totalE) + "\n";
  uint64_t header_size = header.size();

  /* Write header only from rank 0 */
  if (rank == 0)
  {
    result = MPI_File_write(fh, header.c_str(), static_cast<MPI_Offset>(header_size),
                            MPI_CHAR, &status);
    if (result != MPI_SUCCESS)
    {
      char error_string[MPI_MAX_ERROR_STRING];
      int length_of_error_string;
      MPI_Error_string(result, error_string, &length_of_error_string);
      std::cerr << "Rank " << rank << " Error writing header to file: "
                << error_string << std::endl;
      MPI_File_close(&fh);
      MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    }
  }

  /* only header should be written at this point */
  MPI_Barrier(MPI_COMM_WORLD);

  /* Calculate string representation */
  std::string local_data;
  local_data.reserve(edgelist.size() * 25); // Increase reserve size for safety

  /********************************************************************************* 
  ******** IMPORTANT: .mtx files are 1-indexed, adjusting for that       ***********
  ******** by adding 1 to both vertices in the edge list.                ***********
  ******** This is crucial for compatibility with .mtx format.           ***********
  ******** If you want to write a 0-indexed file, remove the +1          ***********
  ******** from the following lines.                                     ***********    
  **********************************************************************************/
  for (const auto &edge : edgelist) {
    local_data += std::to_string(edge.first + 1) + " " + std::to_string(edge.second + 1) + "\n";
  }

  // Get size of local data
  uint64_t local_size = local_data.size();
  uint64_t total_size = 0;
  MPI_Allreduce(&local_size, &total_size, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);

  if (rank == 0)
  {
    std::cout << "Total size of data to write: " << (total_size / 1024.0 / 1024.0 / 1024.0)
              << " GB" << std::endl;
  }

  // Calculate offset for each rank using exclusive scan
  uint64_t offset_adj = 0;
  MPI_Exscan(&local_size, &offset_adj, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);

  if (rank == 0)
    offset_adj = 0;

  // Adjust offset to account for header size
  offset_adj += header_size;

  // Check for empty edgelist to avoid accessing front() on empty vector
  if (edgelist.empty())
  {
    std::cout << "Rank " << rank << " has no edges to write" << std::endl;
    MPI_File_close(&fh);
    return;
  }

  // Ensure all ranks are ready before writing
  MPI_Barrier(MPI_COMM_WORLD);

  // Write data at calculated offset - CHECK THE RETURN VALUE
  result = MPI_File_write_at(fh, static_cast<MPI_Offset>(offset_adj),
                             local_data.c_str(), static_cast<int>(local_size),
                             MPI_CHAR, &status);

  // Wait for all writes to complete
  MPI_Barrier(MPI_COMM_WORLD);

  // Close file
  result = MPI_File_close(&fh);
  if (result != MPI_SUCCESS)
  {
    char error_string[MPI_MAX_ERROR_STRING];
    int length_of_error_string;
    MPI_Error_string(result, error_string, &length_of_error_string);
    std::cerr << "Rank " << rank << " Error closing file: "
              << error_string << std::endl;
  }

  if (rank == 0)
  {
    std::cout << "File writing completed. Total edges: " << totalE << std::endl;
  }
}

int main(int argc, char *argv[])
{
  // Initialize MPI
  MPI_Init(&argc, &argv);

  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  parser_t parser;
  parser.parse(argc, argv);
  if (rank == 0)
    parser.print_config(size);

  // Calculate work distribution
  size_t total_verts = 1ULL << parser.logn;
  size_t total_edges = parser.edges * total_verts; // Total edges to generate
  size_t edges_per_process = total_edges / size;
  size_t remainder = total_edges % size;
  size_t local_count = edges_per_process + (static_cast<size_t>(rank) < remainder ? 1 : 0);

  // start the timer
  auto start_time = MPI_Wtime();

  // Initialize generator
  generator_t generator(parser.logn, parser.logcc, parser.par_a, parser.par_b,
                        parser.par_c, parser.seed, parser.max_depth, parser.block_size,
                        parser.output_file, parser.num_threads, rank, size);

  std::vector<std::pair<uint64_t, uint64_t>> local_edges;
  generator.generate_edges<uint64_t>(local_count, local_edges);

  // Sort and remove duplicates using MXX
  remove_duplicates<uint64_t>(local_edges);

  // Verify total edge count
  size_t local_edge_count = local_edges.size();
  size_t total_generated = 0;
  MPI_Reduce(&local_edge_count, &total_generated, 1, MPI_UNSIGNED_LONG, MPI_SUM, 0, MPI_COMM_WORLD);

  if (rank == 0)
  {
    std::cout << "\nMPI RMAT generation completed:" << std::endl;
    std::cout << "  Total edges generated: " << total_generated << " || " << 100.0 * double(total_generated) / double(total_edges) << "% of expected: " << total_edges << ")" << std::endl;
  }

  // Write edges to file
  write_to_file<uint64_t>(local_edges, parser.output_file);

  auto end_time = MPI_Wtime();
  auto local_duration = end_time - start_time;

  print_timestat(rank, size, local_duration);

  MPI_Finalize();

  return 0;
}
