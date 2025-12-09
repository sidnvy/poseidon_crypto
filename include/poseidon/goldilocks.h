// Goldilocks prime field (p = 2^64 - 2^32 + 1) utilities.
#pragma once

#include <array>
#include <cstdint>
#include <initializer_list>
#include <optional>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace poseidon {

class Goldilocks {
 public:
  static constexpr uint64_t kMod = 0xffffffff00000001ULL;
  static constexpr uint64_t kEpsilon = (1ULL << 32) - 1;
  static constexpr size_t kBytes = 8;

#ifndef POSEIDON_GOLDILOCKS_PORTABLE_128
#define POSEIDON_GOLDILOCKS_PORTABLE_128 0
#endif

  constexpr Goldilocks() : value_(0) {}
  explicit constexpr Goldilocks(uint64_t v) : value_(v % kMod) {}

  static constexpr Goldilocks Zero() { return Goldilocks(0); }
  static constexpr Goldilocks One() { return Goldilocks(1); }
  static constexpr Goldilocks Two() { return Goldilocks(2); }
  static Goldilocks FromSigned(int64_t x) {
    if (x < 0) {
      uint64_t mag = static_cast<uint64_t>(-x);
      return Goldilocks(kMod - (mag % kMod));
    }
    return Goldilocks(static_cast<uint64_t>(x));
  }

  constexpr uint64_t value() const { return canonical(); }
  constexpr uint64_t canonical() const {
    uint64_t v = value_;
    return v >= kMod ? v - kMod : v;
  }

  bool is_zero() const { return canonical() == 0; }

  Goldilocks operator+(const Goldilocks& rhs) const {
#if POSEIDON_GOLDILOCKS_PORTABLE_128
    __uint128_t s = static_cast<__uint128_t>(canonical()) +
                    static_cast<__uint128_t>(rhs.canonical());
    s %= kMod;
    return Goldilocks(static_cast<uint64_t>(s));
#else
    uint64_t a = canonical();
    uint64_t b = rhs.canonical();
    uint64_t sum = a + b;
    uint64_t carry1 = (sum < a) ? 1 : 0;
    uint64_t sum2 = sum + carry1 * kEpsilon;
    uint64_t carry2 = (sum2 < sum) ? 1 : 0;
    if (carry2) sum2 += kEpsilon;  // cannot overflow for this modulus
    return Goldilocks(sum2);
#endif
  }

  Goldilocks operator-(const Goldilocks& rhs) const {
#if POSEIDON_GOLDILOCKS_PORTABLE_128
    uint64_t a = canonical();
    uint64_t b = rhs.canonical();
    if (a >= b) return Goldilocks(a - b);
    return Goldilocks(static_cast<uint64_t>(a + kMod - b));
#else
    uint64_t a = canonical();
    uint64_t b = rhs.canonical();
    uint64_t diff = a - b;
    uint64_t borrow1 = (a < b) ? 1 : 0;
    uint64_t diff2 = diff - borrow1 * kEpsilon;
    uint64_t borrow2 = (diff < borrow1 * kEpsilon) ? 1 : 0;
    if (borrow2) diff2 -= kEpsilon;  // cannot underflow for this modulus
    return Goldilocks(diff2);
#endif
  }

  Goldilocks operator*(const Goldilocks& rhs) const {
#if POSEIDON_GOLDILOCKS_PORTABLE_128
    __uint128_t prod =
        static_cast<__uint128_t>(canonical()) * static_cast<__uint128_t>(rhs.canonical());
    prod %= kMod;
    return Goldilocks(static_cast<uint64_t>(prod));
#else
    uint64_t a = canonical();
    uint64_t b = rhs.canonical();
    __uint128_t full = static_cast<__uint128_t>(a) * static_cast<__uint128_t>(b);
    uint64_t x_lo = static_cast<uint64_t>(full);
    uint64_t x_hi = static_cast<uint64_t>(full >> 64);

    uint64_t x_hi_hi = x_hi >> 32;
    uint64_t x_hi_lo = x_hi & kEpsilon;

    uint64_t t0 = x_lo - x_hi_hi;
    uint64_t borrow = (x_lo < x_hi_hi) ? 1 : 0;
    if (borrow) t0 -= kEpsilon;  // cannot underflow here

    uint64_t t1 = x_hi_lo * kEpsilon;
    uint64_t sum = t0 + t1;
    uint64_t over = (sum < t0) ? 1 : 0;
    uint64_t t2 = sum + kEpsilon * over;
    return Goldilocks(t2);
#endif
  }

  Goldilocks operator-() const { return neg(); }

  Goldilocks neg() const {
    if (is_zero()) return *this;
    return Goldilocks(kMod - canonical());
  }

  Goldilocks dbl() const { return *this + *this; }
  Goldilocks square() const { return (*this) * (*this); }

  Goldilocks pow2(unsigned n) const {
    Goldilocks z = *this;
    for (unsigned i = 0; i < n; ++i) z = z.square();
    return z;
  }

  Goldilocks inv() const {
    if (is_zero()) throw std::runtime_error("inverse of zero");
    // Fermat little theorem: a^(p-2)
    uint64_t exp = kMod - 2;
    Goldilocks base = *this;
    Goldilocks res = Goldilocks::One();
    while (exp) {
      if (exp & 1) res = res * base;
      base = base.square();
      exp >>= 1;
    }
    return res;
  }

  // Tonelli-Shanks since p % 4 == 1.
  std::optional<Goldilocks> sqrt() const {
    if (is_zero()) return Goldilocks::Zero();

    uint64_t p = kMod;
    uint64_t q = p - 1;
    unsigned s = 0;
    while ((q & 1) == 0) {
      q >>= 1;
      ++s;
    }

    // Find quadratic non-residue z
    Goldilocks z = Goldilocks::Two();
    while (true) {
      Goldilocks t = z.pow2(1);  // z^2
      // Compute z^((p-1)/2)
      uint64_t e = (p - 1) >> 1;
      Goldilocks base = z;
      Goldilocks res = Goldilocks::One();
      while (e) {
        if (e & 1) res = res * base;
        base = base.square();
        e >>= 1;
      }
      if (res.value() == p - 1) break;
      z = z + Goldilocks::One();
    }

    Goldilocks c = Goldilocks::One();
    // c = z^q
    {
      uint64_t e = q;
      Goldilocks base = z;
      Goldilocks res = Goldilocks::One();
      while (e) {
        if (e & 1) res = res * base;
        base = base.square();
        e >>= 1;
      }
      c = res;
    }

    Goldilocks x, t;
    // x = a^((q+1)/2), t = a^q
    {
      uint64_t e1 = (q + 1) >> 1;
      uint64_t e2 = q;
      Goldilocks base = *this;
      Goldilocks r1 = Goldilocks::One();
      Goldilocks r2 = Goldilocks::One();
      uint64_t e1_tmp = e1;
      uint64_t e2_tmp = e2;
      while (e1_tmp || e2_tmp) {
        if (e1_tmp & 1) r1 = r1 * base;
        if (e2_tmp & 1) r2 = r2 * base;
        base = base.square();
        e1_tmp >>= 1;
        e2_tmp >>= 1;
      }
      x = r1;
      t = r2;
    }

    uint64_t m_pow = s;
    while (t != Goldilocks::One()) {
      uint64_t i = 1;
      Goldilocks t2i = t.square();
      while (i < m_pow && t2i != Goldilocks::One()) {
        t2i = t2i.square();
        ++i;
      }
      if (i == m_pow) return std::nullopt;
      uint64_t e = m_pow - i - 1;
      Goldilocks b = c;
      for (uint64_t k = 0; k < e; ++k) b = b.square();
      x = x * b;
      c = b.square();
      t = t * c;
      m_pow = i;
    }
    return x;
  }

  std::array<uint8_t, kBytes> to_little_endian() const {
    std::array<uint8_t, kBytes> out{};
    uint64_t v = canonical();
    for (size_t i = 0; i < kBytes; ++i) {
      out[i] = static_cast<uint8_t>(v & 0xFF);
      v >>= 8;
    }
    return out;
  }

  static Goldilocks from_little_endian(const uint8_t* data, size_t len) {
    if (len != kBytes) throw std::runtime_error("invalid length for Goldilocks");
    uint64_t v = 0;
    for (size_t i = 0; i < kBytes; ++i) {
      v |= static_cast<uint64_t>(data[i]) << (8 * i);
    }
    return Goldilocks(v);
  }

  static Goldilocks Sample(std::mt19937_64* rng = nullptr) {
    std::random_device rd;
    std::mt19937_64 gen = rng ? *rng : std::mt19937_64(rd());
    std::uniform_int_distribution<uint64_t> dist(0, kMod - 1);
    return Goldilocks(dist(gen));
  }

  bool operator==(const Goldilocks& rhs) const { return canonical() == rhs.canonical(); }
  bool operator!=(const Goldilocks& rhs) const { return !(*this == rhs); }

 private:
  uint64_t value_;
};

inline Goldilocks Add(const Goldilocks& a, const Goldilocks& b) { return a + b; }

inline Goldilocks Add(std::initializer_list<Goldilocks> terms) {
  Goldilocks acc = Goldilocks::Zero();
  for (const auto& t : terms) acc = acc + t;
  return acc;
}

inline Goldilocks Sub(const Goldilocks& a, const Goldilocks& b) { return a - b; }

inline Goldilocks Mul(const Goldilocks& a, const Goldilocks& b) { return a * b; }

inline Goldilocks Mul(std::initializer_list<Goldilocks> factors) {
  Goldilocks acc = Goldilocks::One();
  for (const auto& f : factors) acc = acc * f;
  return acc;
}

inline Goldilocks Double(const Goldilocks& a) { return a.dbl(); }
inline Goldilocks Neg(const Goldilocks& a) { return a.neg(); }
inline Goldilocks Square(const Goldilocks& a) { return a.square(); }
inline Goldilocks ExpPowerOf2(const Goldilocks& a, unsigned n) { return a.pow2(n); }

inline std::vector<Goldilocks> ArrayFromCanonicalLittleEndianBytes(
    const std::vector<uint8_t>& bytes) {
  if (bytes.size() % Goldilocks::kBytes != 0) {
    throw std::runtime_error("byte length not multiple of 8");
  }
  std::vector<Goldilocks> out;
  for (size_t i = 0; i < bytes.size(); i += Goldilocks::kBytes) {
    out.push_back(Goldilocks::from_little_endian(bytes.data() + i, Goldilocks::kBytes));
  }
  return out;
}

inline std::vector<uint8_t> ArrayToLittleEndianBytes(
    const std::vector<Goldilocks>& elements) {
  std::vector<uint8_t> out;
  out.reserve(elements.size() * Goldilocks::kBytes);
  for (const auto& e : elements) {
    auto bytes = e.to_little_endian();
    out.insert(out.end(), bytes.begin(), bytes.end());
  }
  return out;
}

inline std::vector<Goldilocks> Powers(const Goldilocks& base, size_t count) {
  std::vector<Goldilocks> res(count);
  if (count == 0) return res;
  res[0] = Goldilocks::One();
  for (size_t i = 1; i < count; ++i) res[i] = res[i - 1] * base;
  return res;
}

}  // namespace poseidon

