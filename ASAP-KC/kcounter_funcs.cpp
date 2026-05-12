#include <iostream>
#include <vector>
#include <assert.h>
#include <string>
#include <bitset>
#include <cctype>
#include <unordered_map>
#include <algorithm>
#include <cstring>
#include <map>
#include <fstream>
#include <memory>

#include <shmem.h>
#include "selector.h"

#include "kccommon.hpp"
#include "kcounter.h"

#include <mpi.h>

#include <immintrin.h>

// Functions of the kmercounter class ------------------------------------------
kmer_t inline set_kmer_fast(const uint8_t *s) {
  kmer_t kmer = 0;
  for (int i = 0; i < KMERLEN; ++i) {
    kmer <<= 2;
    kmer |= static_cast<uint64_t>(s[i]);
  }
  return kmer;
}

kmer_t inline update_kmer_fast(kmer_t kmer, uint8_t s) {
  kmer <<= 2;
  kmer |= static_cast<kmer_t>(s);
  return (kmer & KMER_MASK);
}

void kmercounter::get_kmers(std::vector<kmer_t> *send_buf, 
  const uint8_t* read, int readlen, size_t &kmers_in_buffer) {
/*
 * Updates the kmer_send_buf with kmers extracted from the read and 
 * returns the number of kmers extracted.
 * Does NOT check for 'N' characters inside this function. Assumes 
 * reads contains only A,T,C,G characters
 */

  // define the variables 
  kmer_t curr_kmer, prv_kmer;

  // input string is smaller than a kmer 
  if (__builtin_expect(readlen < KMERLEN, 0))  return;

  // deal with the first k-mer separately (suffix only)
  curr_kmer = set_kmer_fast(read);
  (*send_buf)[kmers_in_buffer++] = curr_kmer;
  prv_kmer = curr_kmer;

  if (__builtin_expect(readlen == KMERLEN, 0)) return;
  
  for (int i = KMERLEN; i < readlen; i++) {
    curr_kmer = update_kmer_fast(prv_kmer, read[i]);
    (*send_buf)[kmers_in_buffer++] = curr_kmer;
    prv_kmer = curr_kmer;
  }
}

void kmercounter::read_till_buf_max(uint64_t &read_idx, 
  std::vector<kmer_t> *kmer_send_buf, bool &done_parsing, size_t &kmers_in_buffer) {
/*
 * Parse the read_vector and put the kmers into the kcount_buffer 
 * till either (1.) the max buffer size will exceed after adding kmers 
 * from the next read, or (2.) we exhaust the read_vector. 
 */
  char* rd = rchunk + read_idx;
  int i, left_idx;

  std::vector<uint8_t> base_vec(this->read_len);

  while (kmers_in_buffer <= (APPBUFLEN - this->read_len)) {
    // check for N characters and send the read to get_kmers function
    // then process the read and dump in the kmer_send_buf
    left_idx = 0;

    for (i = 0; i < this->read_len; i++) {
      base_vec[i] = char2base(rd[i]);
      if (__builtin_expect(base_vec[i] == 0xFF, 0)) {
        get_kmers(kmer_send_buf, &base_vec[left_idx], (i - left_idx), kmers_in_buffer);
        left_idx = i + 1;
      }
      if (__builtin_expect(base_vec[i] == 0xF0, 0)) {
        break; /* M detected, exit this for loop */
      }
    }

    if (left_idx < this->read_len - 1) {
      get_kmers(kmer_send_buf, &base_vec[left_idx], (i - left_idx), kmers_in_buffer);
    }

    // move on to the next read in the (*rvec)
    read_idx += this->read_len + 1; // skip current read and one \n char
    if (rchunk[read_idx] != '\0') { 
      // update the read variable
      rd = rchunk + read_idx;
    } else {
      done_parsing = true;
      break; // exits the while loop
    }
  }
}

/*
 * Parse the read_vector and put the kmers into scratch
 * then execute on_kmer function for kmers within each read
 */
template <typename KmerHandler>
void read_and_emit(uint64_t& read_idx, bool& done_parsing,
                    KmerHandler&& on_kmer) {
  char* rd = rchunk + read_idx;
  std::vector<uint8_t> base_vec(this->read_len);
  std::vector<kmer_t> scratch(this->read_len);  // reuse every read


  int i, left_idx;

  while (true) {
    left_idx = 0;

    for (i = 0; i < this->read_len; i++) {
      base_vec[i] = char2base(rd[i]);

      if (__builtin_expect(base_vec[i] == 0xFF, 0)) {
        size_t n = 0;
        get_kmers(&scratch, &base_vec[left_idx], i - left_idx, n);
        for (size_t k = 0; k < n; k++) on_kmer(scratch[k]);
        left_idx = i + 1;
      }
      if (__builtin_expect(base_vec[i] == 0xF0, 0)) break; // 'M' detected
    }

    if (left_idx < this->read_len - 1) {
      size_t n = 0;
      get_kmers(&scratch, &base_vec[left_idx], i - left_idx, n);
      for (size_t k = 0; k < n; k++) on_kmer(scratch[k]);
    }

    read_idx += this->read_len + 1;
    if (rchunk[read_idx] != '\0') {
      rd = rchunk + read_idx;
    } else {
      done_parsing = true;
      break;
    }
  }
}

uint64_t kmercounter::get_global_distinct_kmers(uint32_t size) {
  uint64_t local = size;
  uint64_t global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
  return global;
}

uint64_t kmercounter::get_global_total_kmers(uint32_t size) {
  uint64_t local = 0;
  for (uint32_t i = 0; i < size; i++) local += (*heavydbg)[i].val;
  uint64_t global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
  return global;
}

void kmercounter::print_global_kmer_stats(uint32_t size) {
  uint64_t distinct = get_global_distinct_kmers(size);
  uint64_t total    = get_global_total_kmers(size);
  if (CURR_PE == 0) {
    std::cout << "global distinct kmers: " << distinct << std::endl;
    std::cout << "global total kmers: "    << total    << std::endl;
  }
}

