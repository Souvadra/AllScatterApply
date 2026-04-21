#ifndef COREHELPER_H 
#define COREHELPER_H

#include <mpi.h>
#include <vector>
#include <algorithm>
#include <cassert>

template <typename T>
MPI_Datatype make_pair_datatype() {
  static MPI_Datatype mpi_pair_type = MPI_DATATYPE_NULL;
  if (mpi_pair_type != MPI_DATATYPE_NULL) {
    return mpi_pair_type;
  }
  if (std::is_same<T, int64_t>::value) {
      MPI_Type_contiguous(2, MPI_INT64_T, &mpi_pair_type);
  } else if (std::is_same<T, int32_t>::value) {
      MPI_Type_contiguous(2, MPI_INT32_T, &mpi_pair_type);
  } else {
    std::cerr << "DATATYPE not supported for std::pair yet. " << std::endl;
    exit(-1);
  }
  MPI_Type_commit(&mpi_pair_type);
  return mpi_pair_type;
}

template <typename T>
MPI_Datatype make_mpidatatype() {
  // Map C++ types to MPI types
  if (std::is_same<T, int32_t>::value) {
    return MPI_INT32_T;
  } else if (std::is_same<T, uint32_t>::value) {
    return MPI_UINT32_T;
  } else if (std::is_same<T, int64_t>::value) {
    return MPI_INT64_T;
  } else if (std::is_same<T, uint64_t>::value) {
    return MPI_UINT64_T;
  } else if (std::is_same<T, double>::value) {
    return MPI_DOUBLE;
  } else if (std::is_same<T, float>::value) {
    return MPI_FLOAT;
  } else if (std::is_same<T, std::pair<int64_t, int64_t>>::value) {
    return make_pair_datatype<int64_t>();
  } else {
    /* POD packet fallback (e.g. coreV<uintV>): contiguous bytes.
     * static → one commit per T instantiation. */
    static MPI_Datatype custom_mpitype = MPI_DATATYPE_NULL;
    if (custom_mpitype == MPI_DATATYPE_NULL) {
      MPI_Type_contiguous(sizeof(T), MPI_BYTE, &custom_mpitype);
      MPI_Type_commit(&custom_mpitype);
    }
    return custom_mpitype;
  }
}

template<typename T>
void many2many(const std::vector<T> &send_data, const std::vector<int>& send_counts, std::vector<T> &recv_data, int rank, int nranks) {
  // Calculate total send size
  int64_t total_send_size = static_cast<int64_t>(send_data.size());

  // Prepare send counts and displacements
  std::vector<int> recv_counts(nranks);
  std::vector<int> send_displs(nranks);
  std::vector<int> recv_displs(nranks);

  MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);

  // Calculate total receive size
  int64_t total_recv_size = 0;
  for (int32_t r = 0; r < nranks; r++) {
    total_recv_size += recv_counts[r];
  }

  // Calculate displacements
  send_displs[0] = recv_displs[0] = 0;
  for (int32_t r = 1; r < nranks; r++) {
    send_displs[r] = send_displs[r - 1] + send_counts[r - 1];
    recv_displs[r] = recv_displs[r - 1] + recv_counts[r - 1];
  }

  // Ensure buffers are large enough
  recv_data.resize(total_recv_size);

  MPI_Datatype mpi_type = make_mpidatatype<T>();    
  // perform MPI_Alltoallv using mpi_type
  MPI_Alltoallv(
    send_data.data(), send_counts.data(), send_displs.data(), mpi_type,
    recv_data.data(), recv_counts.data(), recv_displs.data(), mpi_type,
    MPI_COMM_WORLD
  );
}

template <typename T>
void custom_many2many(std::vector<std::vector<T>> &sperpe, std::vector<T> &sbuf, std::vector<T> &rbuf, int rank, int size) {
  std::vector<int> scount(size, 0);

  size_t sbufsizeneeded = 0;
  for (size_t i = 0; i < size; i++) {
    scount[i] = sperpe[i].size();
    sbufsizeneeded += sperpe[i].size();
  }

  sbuf.reserve(sbufsizeneeded);

  for (size_t i = 0; i < size; i++) {
    ska_sort(sperpe[i].begin(), sperpe[i].end(), [](const T &a) {return a.dstvtx;});
    for (size_t j = 0; j < sperpe[i].size(); j++) {
      sbuf.push_back(sperpe[i][j]);
    }
    sperpe[i].clear();
  }
  
  many2many<T>(sbuf, scount, rbuf, rank, size);

  /* clear out the sendbuffers for subsequent rounds */
  sbuf.clear();
}

#endif