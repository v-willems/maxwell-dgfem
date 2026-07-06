#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

struct TriKeyHashFNV1 {
#if SIZE_MAX == 0xffffffffffffffffULL
  static constexpr std::size_t kOffset = 14695981039346656037ull; // 64-bit
  static constexpr std::size_t kPrime = 1099511628211ull;
#else
  static constexpr std::size_t kOffset = 2166136261u; // 32-bit
  static constexpr std::size_t kPrime = 16777619u;
#endif

  std::size_t operator()(std::array<std::size_t, 3> a) const noexcept {
    std::sort(a.begin(), a.end());
    std::size_t h = kOffset;
    for (std::size_t v : a) {
      std::size_t x = v; // hash bytes LSB→MSB for portability
      for (std::size_t i = 0; i < sizeof(std::size_t); ++i) {
        unsigned char b = static_cast<unsigned char>(x & 0xFF);
        h *= kPrime; // FNV-1
        h ^= b;
        x >>= 8;
      }
    }
    return h;
  }
};
