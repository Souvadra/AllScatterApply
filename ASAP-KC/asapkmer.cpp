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


/*
  2: application buffer + packet buffer
  1: packet buffer only
  0: no buffer
*/

#ifndef BUFFER_MODE
#define BUFFER_MODE 2
#endif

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
  using ASAPType = ASAP<kpkt, kmer_t, KMERDATA, KMERPolicy,
                        BIGKSIZE, APPBUFLEN, kpkt, kmer_t>;

  double starttime, endtime, localtime, globaltime;

  KMERDATA* dt = new KMERDATA{heavydbg};

#if BUFFER_MODE == 2
  size_t appbufsize = APPBUFLEN + (2 * this->read_len);
  ASAPType* commobj = new ASAPType(dt, appbufsize);
#else
  ASAPType* commobj = new ASAPType(dt);
#endif

  starttime = MPI_Wtime();

  hclib::finish([=]() {
    commobj->selectr->start();

#if BUFFER_MODE == 2
    bool   done_parsing    = false;
    size_t kmers_in_buffer = 0;
    uint64_t read_idx      = 0;

    while (!done_parsing) {
      read_till_buf_max(read_idx, commobj->appbuf, done_parsing, kmers_in_buffer);
      commobj->EmptyAppBuffer(kmers_in_buffer);
    }

#elif BUFFER_MODE == 1
    bool     done_parsing = false;
    uint64_t read_idx     = 0;

    read_and_emit(read_idx, done_parsing, [&](kmer_t kmer) {
      commobj->Add2PktBuffer(kpkt{kmer, 1});
    });

#else
    bool     done_parsing = false;
    uint64_t read_idx     = 0;

    read_and_emit(read_idx, done_parsing, [&](kmer_t kmer) {
      kpkt pkt{kmer, 1};
      int  owner = KMERPolicy::owner_pe(pkt.key);
      typename ASAPType::msgpkt direct_pkt;
      direct_pkt.keys[0] = pkt;
      direct_pkt.size    = 1;
      commobj->selectr->send(PUT, direct_pkt, owner);
    });
#endif

    commobj->EmptyPkt();
  });
  delete commobj;

  uint32_t result_size = heavydbg->size();
  sortNacc_complex<kpkt>(heavydbg, result_size);

  endtime   = MPI_Wtime();
  localtime = endtime - starttime;
  MPI_Reduce(&localtime, &globaltime, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
  if (CURR_PE == 0)
    std::cout << "kmer counting time: " << globaltime << " seconds\n";

  print_global_kmer_stats(result_size);
}


void kmercounter::run_kcount_simple() {
  using ASAPType = ASAP<kpkt, kmer_t, sKMERDATA, sKMERPolicy,
                        PKTBUFLEN, APPBUFLEN, kmer_t, kmer_t>;

  double starttime, endtime, localtime, globaltime;

  sKMERDATA* dt = new sKMERDATA{kmervec};

#if BUFFER_MODE == 2
  size_t appbufsize = APPBUFLEN + (2 * this->read_len);
  ASAPType* commobj = new ASAPType(dt, appbufsize);
#else
  ASAPType* commobj = new ASAPType(dt);
#endif

  starttime = MPI_Wtime();

  hclib::finish([=]() {
    commobj->selectr->start();

#if BUFFER_MODE == 2
    bool     done_parsing    = false;
    size_t   kmers_in_buffer = 0;
    uint64_t read_idx        = 0;

    while (!done_parsing) {
      read_till_buf_max(read_idx, commobj->appbuf, done_parsing, kmers_in_buffer);
      commobj->EmptyAppBuffer(kmers_in_buffer);
    }

#elif BUFFER_MODE == 1
    bool     done_parsing = false;
    uint64_t read_idx     = 0;

    read_and_emit(read_idx, done_parsing, [&](kmer_t kmer) {
      commobj->Add2PktBuffer(kmer);
    });

#else
    bool     done_parsing = false;
    uint64_t read_idx     = 0;

    read_and_emit(read_idx, done_parsing, [&](kmer_t kmer) {
      int owner = sKMERPolicy::owner_pe(kmer);
      typename ASAPType::msgpkt direct_pkt;
      direct_pkt.keys[0] = kmer;
      direct_pkt.size    = 1;
      commobj->selectr->send(PUT, direct_pkt, owner);
    });
#endif

    commobj->EmptyPkt();
  });
  delete commobj;

  uint32_t result_size = 0;
  heavydbg->resize(INIT_DBG_SIZE);
  sortNacc_simple<kmer_t, kpkt>(kmervec, heavydbg, result_size);
  kmervec->clear();

  endtime   = MPI_Wtime();
  localtime = endtime - starttime;
  MPI_Reduce(&localtime, &globaltime, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
  if (CURR_PE == 0)
    std::cout << "kmer counting time: " << globaltime << " seconds\n";

  print_global_kmer_stats(result_size);
}