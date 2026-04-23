#ifndef COMMON_H
#define COMMON_H
#include <iostream>
#include <cstdint>

typedef enum DistributeType {
  BLOCKVERTEX,
  BLOCKEDGE
} distribute_t;

#ifndef CCTHRESH
#define CCTHRESH 20
#endif 

#define GLOBALSEED 0x9E3779B97F4A7C15

inline uint64_t MurmurHash64A (uint64_t key, uint64_t seed) {
  const uint64_t m = 0xc6a4a7935bd1e995;
  const int r = 47;

  uint64_t h = seed ^ (8 * m);

  uint64_t k = key;
  k *= m; 
  k ^= k >> r; 
  k *= m; 
  
  h ^= k;
  h *= m; 

  h ^= h >> r; 
  h *= m; 
  h ^= h >> r; 

  return h;
}



#endif //COMMON_H