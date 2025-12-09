// Quintic extension field over Goldilocks: F_p^5 with basis (1, u, u^2, u^3, u^4).
#pragma once

#include "poseidon/goldilocks.h"

#include <array>
#include <optional>
#include <vector>

namespace poseidon {

class GoldilocksQuintic {
 public:
  static constexpr size_t kDegree = 5;
  static constexpr size_t kBytes = Goldilocks::kBytes * kDegree;

  GoldilocksQuintic() : limbs_{Goldilocks::Zero(), Goldilocks::Zero(),
                               Goldilocks::Zero(), Goldilocks::Zero(),
                               Goldilocks::Zero()} {}
  explicit GoldilocksQuintic(const std::array<Goldilocks, kDegree>& limbs)
      : limbs_(limbs) {}

  static GoldilocksQuintic Zero() { return GoldilocksQuintic(); }
  static GoldilocksQuintic One() {
    return GoldilocksQuintic(
        {Goldilocks::One(), Goldilocks::Zero(), Goldilocks::Zero(),
         Goldilocks::Zero(), Goldilocks::Zero()});
  }
  static GoldilocksQuintic Two() { return FromUint64Array({2, 0, 0, 0, 0}); }
  static GoldilocksQuintic FromBase(const Goldilocks& f0) {
    return GoldilocksQuintic({f0, Goldilocks::Zero(), Goldilocks::Zero(),
                              Goldilocks::Zero(), Goldilocks::Zero()});
  }
  static GoldilocksQuintic FromUint64Array(
      const std::array<uint64_t, kDegree>& v) {
    return GoldilocksQuintic({Goldilocks(v[0]), Goldilocks(v[1]),
                              Goldilocks(v[2]), Goldilocks(v[3]),
                              Goldilocks(v[4])});
  }

  std::array<Goldilocks, kDegree> limbs() const { return limbs_; }

  bool is_zero() const {
    for (const auto& l : limbs_) {
      if (!l.is_zero()) return false;
    }
    return true;
  }
  bool operator==(const GoldilocksQuintic& rhs) const {
    return limbs_ == rhs.limbs_;
  }
  bool operator!=(const GoldilocksQuintic& rhs) const { return !(*this == rhs); }

  GoldilocksQuintic operator+(const GoldilocksQuintic& rhs) const {
    GoldilocksQuintic out;
    for (size_t i = 0; i < kDegree; ++i) out.limbs_[i] = limbs_[i] + rhs.limbs_[i];
    return out;
  }

  GoldilocksQuintic operator-(const GoldilocksQuintic& rhs) const {
    GoldilocksQuintic out;
    for (size_t i = 0; i < kDegree; ++i) out.limbs_[i] = limbs_[i] - rhs.limbs_[i];
    return out;
  }

  GoldilocksQuintic operator*(const GoldilocksQuintic& rhs) const {
    const Goldilocks w = Goldilocks(3);

    const Goldilocks& a0 = limbs_[0];
    const Goldilocks& a1 = limbs_[1];
    const Goldilocks& a2 = limbs_[2];
    const Goldilocks& a3 = limbs_[3];
    const Goldilocks& a4 = limbs_[4];

    const Goldilocks& b0 = rhs.limbs_[0];
    const Goldilocks& b1 = rhs.limbs_[1];
    const Goldilocks& b2 = rhs.limbs_[2];
    const Goldilocks& b3 = rhs.limbs_[3];
    const Goldilocks& b4 = rhs.limbs_[4];

    Goldilocks a0b0 = a0 * b0;
    Goldilocks a1b4 = a1 * b4;
    Goldilocks a2b3 = a2 * b3;
    Goldilocks a3b2 = a3 * b2;
    Goldilocks a4b1 = a4 * b1;
    Goldilocks c0 = a0b0 + w * (a1b4 + a2b3 + a3b2 + a4b1);

    Goldilocks a0b1 = a0 * b1;
    Goldilocks a1b0 = a1 * b0;
    Goldilocks a2b4 = a2 * b4;
    Goldilocks a3b3 = a3 * b3;
    Goldilocks a4b2 = a4 * b2;
    Goldilocks c1 = a0b1 + a1b0 + w * (a2b4 + a3b3 + a4b2);

    Goldilocks a0b2 = a0 * b2;
    Goldilocks a1b1 = a1 * b1;
    Goldilocks a2b0 = a2 * b0;
    Goldilocks a3b4 = a3 * b4;
    Goldilocks a4b3 = a4 * b3;
    Goldilocks c2 = a0b2 + a1b1 + a2b0 + w * (a3b4 + a4b3);

    Goldilocks a0b3 = a0 * b3;
    Goldilocks a1b2 = a1 * b2;
    Goldilocks a2b1 = a2 * b1;
    Goldilocks a3b0 = a3 * b0;
    Goldilocks a4b4 = a4 * b4;
    Goldilocks c3 = a0b3 + a1b2 + a2b1 + a3b0 + w * a4b4;

    Goldilocks a0b4 = a0 * b4;
    Goldilocks a1b3 = a1 * b3;
    Goldilocks a2b2 = a2 * b2;
    Goldilocks a3b1 = a3 * b1;
    Goldilocks a4b0 = a4 * b0;
    Goldilocks c4 = a0b4 + a1b3 + a2b2 + a3b1 + a4b0;

    return GoldilocksQuintic({c0, c1, c2, c3, c4});
  }

  GoldilocksQuintic operator-() const { return neg(); }

  GoldilocksQuintic square() const {
    const Goldilocks w = Goldilocks(3);
    const Goldilocks double_w = w + w;

    const Goldilocks& a0 = limbs_[0];
    const Goldilocks& a1 = limbs_[1];
    const Goldilocks& a2 = limbs_[2];
    const Goldilocks& a3 = limbs_[3];
    const Goldilocks& a4 = limbs_[4];

    Goldilocks a0s = a0 * a0;
    Goldilocks a1a4 = a1 * a4;
    Goldilocks a2a3 = a2 * a3;
    Goldilocks c0 = a0s + double_w * (a1a4 + a2a3);

    Goldilocks a0Double = a0 + a0;
    Goldilocks a1Double = a1 + a1;

    Goldilocks c1 = a0Double * a1 + double_w * (a2 * a4) + w * (a3 * a3);
    Goldilocks c2 = a0Double * a2 + (a1 * a1) + double_w * (a4 * a3);
    Goldilocks c3 = a0Double * a3 + a1Double * a2 + w * (a4 * a4);
    Goldilocks c4 = a0Double * a4 + a1Double * a3 + (a2 * a2);

    return GoldilocksQuintic({c0, c1, c2, c3, c4});
  }

  GoldilocksQuintic dbl() const { return *this + *this; }

  GoldilocksQuintic mul_scalar(const Goldilocks& s) const {
    GoldilocksQuintic out;
    for (size_t i = 0; i < kDegree; ++i) out.limbs_[i] = limbs_[i] * s;
    return out;
  }

  GoldilocksQuintic neg() const {
    GoldilocksQuintic out;
    for (size_t i = 0; i < kDegree; ++i) out.limbs_[i] = limbs_[i].neg();
    return out;
  }

  GoldilocksQuintic inv_or_zero() const {
    if (is_zero()) return Zero();
    GoldilocksQuintic d = frobenius();
    GoldilocksQuintic e = d * d.frobenius();
    GoldilocksQuintic f = e * e.repeated_frobenius(2);

    Goldilocks a0b0 = limbs_[0] * f.limbs_[0];
    Goldilocks a1b4 = limbs_[1] * f.limbs_[4];
    Goldilocks a2b3 = limbs_[2] * f.limbs_[3];
    Goldilocks a3b2 = limbs_[3] * f.limbs_[2];
    Goldilocks a4b1 = limbs_[4] * f.limbs_[1];
    Goldilocks w = Goldilocks(3);
    Goldilocks sum = a1b4 + a2b3 + a3b2 + a4b1;
    Goldilocks denom = a0b0 + w * sum;
    Goldilocks denom_inv = denom.inv();
    return f.mul_scalar(denom_inv);
  }

  GoldilocksQuintic ExpPowerOf2(int power) const {
    GoldilocksQuintic res = *this;
    for (int i = 0; i < power; ++i) res = res.square();
    return res;
  }

  GoldilocksQuintic frobenius(int count = 1) const {
    return repeated_frobenius(count);
  }

  GoldilocksQuintic repeated_frobenius(int count) const {
    if (count == 0) return *this;
    int c = count % static_cast<int>(kDegree);
    if (c == 0) return *this;

    Goldilocks z0 = Goldilocks(1041288259238279555ULL);  // FP5_DTH_ROOT
    for (int i = 1; i < c; ++i) {
      z0 = z0 * Goldilocks(1041288259238279555ULL);
    }

    GoldilocksQuintic out;
    auto powers = Powers(z0, kDegree);
    for (size_t i = 0; i < kDegree; ++i) {
      out.limbs_[i] = limbs_[i] * powers[i];
    }
    return out;
  }

  Goldilocks legendre() const {
    GoldilocksQuintic frob1 = frobenius();
    GoldilocksQuintic frob2 = frob1.frobenius();
    GoldilocksQuintic frob1_times_frob2 = frob1 * frob2;
    GoldilocksQuintic frob2_frob1_times_frob2 =
        frob1_times_frob2.repeated_frobenius(2);
    GoldilocksQuintic xr_ext = (*this) * frob1_times_frob2 * frob2_frob1_times_frob2;
    Goldilocks xr = xr_ext.limbs_[0];
    Goldilocks xr31 = xr.pow2(31);
    Goldilocks xr31_inv = xr31.inv();
    Goldilocks xr63 = xr31.pow2(32);
    return xr63 * xr31_inv;
  }

  std::optional<GoldilocksQuintic> sqrt() const {
    GoldilocksQuintic v = this->ExpPowerOf2(31);
    GoldilocksQuintic d = (*this) * v.ExpPowerOf2(32) * v.inv_or_zero();
    GoldilocksQuintic e = (d * d.repeated_frobenius(2)).frobenius();
    GoldilocksQuintic f = e.square();
    Goldilocks x0f0 = limbs_[0] * f.limbs_[0];
    Goldilocks x1f4 = limbs_[1] * f.limbs_[4];
    Goldilocks x2f3 = limbs_[2] * f.limbs_[3];
    Goldilocks x3f2 = limbs_[3] * f.limbs_[2];
    Goldilocks x4f1 = limbs_[4] * f.limbs_[1];
    Goldilocks three = Goldilocks(3);
    Goldilocks g = x0f0 + three * (x1f4 + x2f3 + x3f2 + x4f1);
    auto s_opt = g.sqrt();
    if (!s_opt.has_value()) return std::nullopt;
    GoldilocksQuintic s_fp5 = FromBase(*s_opt);
    GoldilocksQuintic e_inv = e.inv_or_zero();
    return s_fp5 * e_inv;
  }

  std::optional<GoldilocksQuintic> canonical_sqrt() const {
    auto sqrt_opt = sqrt();
    if (!sqrt_opt.has_value()) return std::nullopt;
    GoldilocksQuintic x = *sqrt_opt;
    if (sgn0(x)) return GoldilocksQuintic(x.neg());
    return x;
  }

  std::array<uint8_t, kBytes> to_little_endian() const {
    std::array<uint8_t, kBytes> out{};
    for (size_t i = 0; i < kDegree; ++i) {
      auto limb_bytes = limbs_[i].to_little_endian();
      for (size_t j = 0; j < Goldilocks::kBytes; ++j) {
        out[i * Goldilocks::kBytes + j] = limb_bytes[j];
      }
    }
    return out;
  }

  static std::optional<GoldilocksQuintic> FromCanonicalLittleEndian(
      const std::array<uint8_t, kBytes>& in) {
    std::array<Goldilocks, kDegree> limbs{};
    for (size_t i = 0; i < kDegree; ++i) {
      limbs[i] = Goldilocks::from_little_endian(
          in.data() + i * Goldilocks::kBytes, Goldilocks::kBytes);
    }
    return GoldilocksQuintic(limbs);
  }

 private:
  bool sgn0(const GoldilocksQuintic& x) const {
    bool sign = false;
    bool zero = true;
    for (const auto& limb : x.limbs_) {
      bool sign_i = (limb.canonical() & 1) == 0;
      bool zero_i = limb.is_zero();
      sign = sign || (zero && sign_i);
      zero = zero && zero_i;
    }
    return sign;
  }

  std::array<Goldilocks, kDegree> limbs_;
};

// Convenience helpers mirroring Go API
inline GoldilocksQuintic Add(const GoldilocksQuintic& a,
                             const GoldilocksQuintic& b) {
  return a + b;
}
inline GoldilocksQuintic Sub(const GoldilocksQuintic& a,
                             const GoldilocksQuintic& b) {
  return a - b;
}
inline GoldilocksQuintic Mul(const GoldilocksQuintic& a,
                             const GoldilocksQuintic& b) {
  return a * b;
}
inline GoldilocksQuintic Square(const GoldilocksQuintic& a) { return a.square(); }
inline GoldilocksQuintic Double(const GoldilocksQuintic& a) { return a.dbl(); }
inline GoldilocksQuintic Neg(const GoldilocksQuintic& a) { return a.neg(); }

}  // namespace poseidon

