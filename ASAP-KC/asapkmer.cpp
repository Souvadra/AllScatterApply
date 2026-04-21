#include <iostream>
#include <vector>
#include <assert.h>
#include <algorithm>
#include <cstring>
#include <mpi.h>
#include <shmem.h>

#include "selector.h"
#include "kccommon.hpp"
#include "kcounter.h"
#include "ska_sort.h"
#include "ASAP.h"

template <typename OUTPUTT>
void sortNacc_complex(std::vector<OUTPUTT> *vec, uint32_t &size) {
  if (__builtin_expect(size == 0, 0)) return;

  /* First sort the vector */
  ska_sort(vec->begin(), vec->begin() + size, [](const OUTPUTT &a) {return a.key;});

  /* using iterators to make the code more efficient */
  auto it = vec->begin();
  auto end = vec->begin() + size;

  /* output iterator, location at which we'll write */
  auto out_it = vec->begin();

  OUTPUTT curr_pkt = std::move(*it);
  it++;

  while (it != end) {
    if (it->key == curr_pkt.key) {
      curr_pkt.val += it->val;
    } else {
      /* write it to the output vector (same as input vector) */
      *out_it = std::move(curr_pkt);
      out_it++;

      /* update the curr_pkt variable */
      curr_pkt = std::move(*it);
    }
    it++;
  }

  *out_it = std::move(curr_pkt);
  size = std::distance(vec->begin(), out_it) + 1;
}

template <typename INPUTT, typename OUTPUTT>
void sortNacc_simple(std::vector<INPUTT>* src, std::vector<OUTPUTT>* dst, uint32_t &size) {
  uint32_t src_size = src->size();
  if (src_size == 0) return;

  ska_sort(src->begin(), src->begin() + src_size);
  INPUTT curr_kmer = (*src)[0];
  count_t curr_count = 1;

  for (uint32_t i = 1; i < src_size; i++) {
    INPUTT kmer = (*src)[i];
    if (kmer == curr_kmer) {
      curr_count++;
    } else {
      (*dst)[size] = {curr_kmer, curr_count};
      size++;
      if (__builtin_expect(size == dst->size(), 0)) {
        dst->resize(2 * size);
      }
      curr_kmer = kmer;
      curr_count = 1;
    }
  }
  (*dst)[size] = {curr_kmer, curr_count};
  size++;
}

void kmercounter::run_kcount_complex() {
  double starttime, endtime, localtime, globaltime;

  // Build the struct that'll be the data argument for ASAP
  size_t appbufsize = APPBUFLEN + (2 * this->read_len);
  KMERDATA* dt = new KMERDATA{heavydbg};
  ASAP<kpkt, kmer_t, KMERDATA, KMERPolicy, BIGKSIZE, APPBUFLEN, kpkt, kmer_t>* commobj = 
    new ASAP<kpkt, kmer_t, KMERDATA, KMERPolicy, BIGKSIZE, APPBUFLEN, kpkt, kmer_t>(dt, appbufsize);

  // Phase 1: Generate the k-mers and send them to their destination processors
  starttime = MPI_Wtime();

  hclib::finish([=]() {
    bool done_parsing = false;
    uint64_t kmers_in_buffer = 0;
    uint64_t read_idx = 0;

    commobj->selectr->start();
    while (!done_parsing) {
      read_till_buf_max(read_idx, commobj->appbuf, done_parsing, kmers_in_buffer);
      commobj->EmptyAppBuffer(kmers_in_buffer);
      // kmers_in_buffer = 0;
    }
    commobj->EmptyPkt();
  });
  delete commobj;

  // Phase 2: Sort And Merge the received k-mers to get their final counts
  // heavydbg->resize(dt->hsize);

  uint32_t result_size = heavydbg->size();
  sortNacc_complex<kpkt>(heavydbg, result_size);

  endtime = MPI_Wtime();

  localtime = endtime - starttime;
  MPI_Reduce(&localtime, &globaltime, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
  if (CURR_PE == 0){
    std::cout << "kmer counting time: " << globaltime << " seconds";
    std::cout << std::endl;
  }

  print_global_kmer_stats(result_size);
}

void kmercounter::run_kcount_simple() {
  double starttime, endtime, localtime, globaltime;

  // Build the struct that'll be the data argument for ASAP
  size_t appbufsize = APPBUFLEN + (2 * this->read_len);
  sKMERDATA* dt = new sKMERDATA{kmervec};
  ASAP<kpkt, kmer_t, sKMERDATA, sKMERPolicy, PKTBUFLEN, APPBUFLEN, kmer_t, kmer_t>* commobj = 
    new ASAP<kpkt, kmer_t, sKMERDATA, sKMERPolicy, PKTBUFLEN, APPBUFLEN, kmer_t, kmer_t>(dt, appbufsize);

  // Phase 1: Generate the k-mers and send them to their destination processors
  starttime = MPI_Wtime();

  hclib::finish([=]() {
    bool done_parsing = false;
    uint64_t kmers_in_buffer = 0;
    uint64_t read_idx = 0;

    commobj->selectr->start();
    while (!done_parsing) {
      read_till_buf_max(read_idx, commobj->appbuf, done_parsing, kmers_in_buffer);
      commobj->EmptyAppBuffer(kmers_in_buffer);
      // kmers_in_buffer = 0;
    }
    commobj->EmptyPkt();
  });
  delete commobj;

  // Phase 2: Sort And Merge the received k-mers to get their final counts
  uint32_t result_size = 0;
  heavydbg->resize(INIT_DBG_SIZE);
  sortNacc_simple<kmer_t, kpkt>(kmervec, heavydbg, result_size);
  // sort_and_count_raw_kmers(kmervec, heavydbg,  result_size);

  endtime = MPI_Wtime();

  kmervec->clear(); // we don't need it anymore

  localtime = endtime - starttime;
  MPI_Reduce(&localtime, &globaltime, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
  if (CURR_PE == 0){
    std::cout << "kmer counting time: " << globaltime << " seconds";
    std::cout << std::endl;
  }

  print_global_kmer_stats(result_size);
}