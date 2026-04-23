#ifndef PACKEDINT_HPP
#define PACKEDINT_HPP
#include <cstdint>

inline uint64_t pack(const uint32_t& a, const uint32_t& b) {
  return (uint64_t(a) << 32) | b;
}

inline uint32_t get_a(const uint64_t& x) {
  return static_cast<uint32_t>(x >> 32);
}

inline uint32_t get_b(const uint64_t& x) {
  return static_cast<uint32_t>(x & 0xFFFFFFFF);
}

inline void increment_b(uint64_t& x){
  x++;
}


/************************************************/
template <typename uintV>
inline uintV packbit(const uintV& a, const uint8_t& b) {
  return (a << 1) | b;
}
template <typename uintV>
inline uintV get_63front(const uintV& x) {
  return x >> 1;
}
template <typename uintV>
inline uint8_t get_1back(const uintV& x) {
  return static_cast<uint8_t>(x & 1);
}


#endif
