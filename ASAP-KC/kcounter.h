#ifndef __KCOUNTER_H
#define __KCOUNTER_H

#include <iostream>
#include <vector>
#include "kccommon.hpp"

#define EVEN_MASK 0xAAAAAAAAAAAAAAAAULL // 101010....101010
#define ODD_MASK  0x5555555555555555ULL // 010101....010101

// #define HITTERMAX 10

// enum kmer_pkt_type{NORMAL, HEAVY};

typedef struct kpkt_type {
  kmer_t key;
  count_t val;
} kpkt;

/************************** kmer-counting class *************************/
class kmercounter {
  struct KMERDATA {
    std::vector<kpkt> *heavydbg;
  };

  struct KMERPolicy {
    static int owner_pe(kmer_t key) {
      /* example of a randomly chosen 64-bit seed */
      const uint64_t seed = 0x9E3779B97F4A7C15;
      return MurmurHash64A(key, seed) % TOTAL_PE;
    }
    
    static bool Merge(kpkt &l, kpkt &r) {
      const bool eq = (l.key == r.key);
      l.val += static_cast<kmer_t>(eq) * r.val;
      return eq;
    }

    static void UponRecv(KMERDATA* dt, kpkt keyval) {
      dt->heavydbg->push_back(keyval);
    }

  };

  struct sKMERDATA {
    std::vector<kmer_t>* kmervec;
  };
  
  struct sKMERPolicy {
    static int owner_pe(kmer_t key) {
      /* example of a randomly chosen 64-bit seed */
      const uint64_t seed = 0x9E3779B97F4A7C15;
      return MurmurHash64A(key, seed) % TOTAL_PE;
    }

    static void UponRecv(sKMERDATA* dt, kmer_t key) {
      dt->kmervec->push_back(key);
    }
  };
  
private:
public:
  std::vector<kmer_t> *kmervec;
  std::vector<kpkt> *heavydbg;
  char* rchunk;
  int read_len;
  int complex_mode;

  kmercounter(char* read_chunk, int read_len, int complex_mode) {
    this->rchunk = read_chunk;
    this->read_len = read_len;
    this->complex_mode = complex_mode;
    this->heavydbg = new std::vector<kpkt>();
    this->heavydbg->reserve(INIT_DBG_SIZE);

    if (complex_mode == 0) {
      this->kmervec = new std::vector<kmer_t>();
      this->kmervec->reserve(INIT_DBG_SIZE);
      run_kcount_simple();
    } else {
      run_kcount_complex();
    }
  }

  ~kmercounter() {
    delete heavydbg;
  }

  void get_kmers(std::vector<kmer_t> *sendbuf, const uint8_t* read, int readlen, uint64_t &kmers_in_buffer);
  void read_till_buf_max(uint64_t &read_idx, std::vector<kmer_t> *sendbuf, bool &done_parsing, uint64_t &kmers_in_buffer);
  
  template <typename KmerHandler>
  void read_and_emit(uint64_t& read_idx, bool& done_parsing, KmerHandler&& on_kmer) {
    char* rd = rchunk + read_idx;
    std::vector<uint8_t> base_vec(this->read_len);
    std::vector<kmer_t> scratch(this->read_len);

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
        if (__builtin_expect(base_vec[i] == 0xF0, 0)) break;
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

  uint64_t get_global_distinct_kmers(uint32_t size);
  uint64_t get_global_total_kmers(uint32_t size);
  void print_global_kmer_stats(uint32_t size);

  void run_kcount_complex();
  void run_kcount_simple();
};

#endif  // __KCOUNTER_H
