// ECgFp5 scalar and curve operations (header-only).
#pragma once

#include <array>
#include <stdexcept>
#include <utility>
#include <vector>

#include "poseidon/goldilocks_quintic_extension.h"

namespace poseidon {

struct U128 {
  uint64_t hi{};
  uint64_t lo{};

  static U128 From64(uint64_t v) { return U128{0, v}; }

  U128 Add64(uint64_t n) const {
    unsigned __int128 s = static_cast<unsigned __int128>(lo) + n;
    return U128{hi + static_cast<uint64_t>(s >> 64), static_cast<uint64_t>(s)};
  }

  U128 Sub64(uint64_t n) const {
    unsigned __int128 a = static_cast<unsigned __int128>(lo);
    unsigned __int128 b = static_cast<unsigned __int128>(n);
    unsigned __int128 d = a - b;
    uint64_t borrow = (a < b) ? 1 : 0;
    return U128{hi - borrow, static_cast<uint64_t>(d)};
  }

  U128 Mul64(uint64_t n) const {
    unsigned __int128 p = static_cast<unsigned __int128>(lo) * n;
    unsigned __int128 hi_part = static_cast<unsigned __int128>(hi) * n;
    p += (hi_part << 64);
    uint64_t new_hi = static_cast<uint64_t>(p >> 64);
    return U128{new_hi, static_cast<uint64_t>(p)};
  }
};

struct ECgFp5Point;

struct AffinePoint {
  GoldilocksQuintic x;
  GoldilocksQuintic u;

  ECgFp5Point ToPoint() const;

  void SetNeg() { u = u.neg(); }

  // Constant-time lookup in window. win[i] == (i+1)*P for i>=0
  void SetLookup(const std::vector<AffinePoint>& win, int32_t k) {
    uint32_t sign = static_cast<uint32_t>(k >> 31);
    uint32_t ka = (static_cast<uint32_t>(k) ^ sign) - sign;  // abs
    uint32_t km1 = ka - 1;
    GoldilocksQuintic lx = GoldilocksQuintic::Zero();
    GoldilocksQuintic lu = GoldilocksQuintic::Zero();
    for (size_t i = 0; i < win.size(); ++i) {
      uint32_t m = km1 - static_cast<uint32_t>(i);
      uint64_t c1 = (static_cast<uint64_t>(m) | (static_cast<uint64_t>(~m) + 1)) >> 31;
      uint64_t c = static_cast<uint64_t>(c1) - 1;
      if (c != 0) {
        lx = win[i].x;
        lu = win[i].u;
      }
    }
    uint64_t cm = static_cast<uint64_t>(sign) | (static_cast<uint64_t>(sign) << 32);
    x = lx;
    u = lu;
    if (cm != 0) u = u.neg();
  }
};

inline AffinePoint Lookup(const std::vector<AffinePoint>& win, int32_t k) {
  AffinePoint r;
  r.SetLookup(win, k);
  return r;
}

inline AffinePoint LookupVarTime(const std::vector<AffinePoint>& win, int32_t k) {
  if (k == 0) return AffinePoint{GoldilocksQuintic::Zero(), GoldilocksQuintic::Zero()};
  if (k > 0) return win[static_cast<size_t>(k - 1)];
  AffinePoint res = win[static_cast<size_t>(-k - 1)];
  res.SetNeg();
  return res;
}

class ECgFp5Scalar {
 public:
  ECgFp5Scalar() : limbs_{} {}
  explicit ECgFp5Scalar(const std::array<uint64_t, 5>& limbs) : limbs_(limbs) {}
  ECgFp5Scalar(uint64_t a0, uint64_t a1, uint64_t a2, uint64_t a3, uint64_t a4)
      : limbs_{a0, a1, a2, a3, a4} {}

  static ECgFp5Scalar Zero() { return ECgFp5Scalar(std::array<uint64_t, 5>{0, 0, 0, 0, 0}); }
  static ECgFp5Scalar One() { return ECgFp5Scalar(std::array<uint64_t, 5>{1, 0, 0, 0, 0}); }
  static ECgFp5Scalar Two() { return ECgFp5Scalar(std::array<uint64_t, 5>{2, 0, 0, 0, 0}); }
  static ECgFp5Scalar NegOne() {
    return ECgFp5Scalar(std::array<uint64_t, 5>{0xE80FD996948BFFE0ULL, 0xE8885C39D724A09CULL,
                                                0x7FFFFFE6CFB80639ULL, 0x7FFFFFF100000016ULL,
                                                0x7FFFFFFD80000007ULL});
  }

  const std::array<uint64_t, 5>& limbs() const { return limbs_; }

  bool IsZero() const {
    for (auto v : limbs_) {
      if (v != 0) return false;
    }
    return true;
  }

  bool Equals(const ECgFp5Scalar& rhs) const { return limbs_ == rhs.limbs_; }

  uint8_t SplitNibble(size_t idx) const {
    size_t limb = idx / 16;
    size_t shift = (idx % 16) * 4;
    return static_cast<uint8_t>((limbs_[limb] >> shift) & 0xF);
  }

  std::array<uint8_t, 80> SplitTo4BitLimbs() const {
    std::array<uint8_t, 80> out{};
    for (size_t i = 0; i < 80; ++i) out[i] = SplitNibble(i);
    return out;
  }

  // raw addition (no reduction)
  ECgFp5Scalar AddInner(const ECgFp5Scalar& a) const {
    ECgFp5Scalar r;
    uint64_t c = 0;
    for (size_t i = 0; i < 5; ++i) {
      unsigned __int128 s = static_cast<unsigned __int128>(limbs_[i]) + a.limbs_[i] + c;
      r.limbs_[i] = static_cast<uint64_t>(s);
      c = static_cast<uint64_t>(s >> 64);
    }
    return r;
  }

  // raw subtraction (no reduction), returns borrow flag (true if borrow)
  std::pair<ECgFp5Scalar, bool> SubInner(const ECgFp5Scalar& a) const {
    ECgFp5Scalar r;
    uint64_t c = 0;
    for (size_t i = 0; i < 5; ++i) {
      unsigned __int128 lhs = static_cast<unsigned __int128>(limbs_[i]);
      unsigned __int128 rhs = static_cast<unsigned __int128>(a.limbs_[i]) + c;
      uint64_t out = static_cast<uint64_t>(lhs - rhs);
      r.limbs_[i] = out;
      c = (lhs < rhs) ? 1 : 0;
    }
    return {r, c != 0};
  }

  static ECgFp5Scalar Select(bool cond, const ECgFp5Scalar& a0, const ECgFp5Scalar& a1) {
    uint64_t m = cond ? ~uint64_t{0} : 0;
    ECgFp5Scalar r;
    for (size_t i = 0; i < 5; ++i) {
      r.limbs_[i] = a0.limbs_[i] ^ (m & (a0.limbs_[i] ^ a1.limbs_[i]));
    }
    return r;
  }

  ECgFp5Scalar Add(const ECgFp5Scalar& rhs) const {
    auto r0 = AddInner(rhs);
    auto [r1, borrow] = r0.SubInner(kN());
    return Select(borrow, r1, r0);  // if borrow: r0; else: r1
  }

  ECgFp5Scalar Sub(const ECgFp5Scalar& rhs) const {
    auto [r0, borrow] = SubInner(rhs);
    auto r1 = r0.AddInner(kN());
    return Select(borrow, r0, r1);
  }

  ECgFp5Scalar Neg() const { return ECgFp5Scalar().Sub(*this); }

  ECgFp5Scalar Mul(const ECgFp5Scalar& rhs) const { return MontyMul(kR2()).MontyMul(rhs); }

  ECgFp5Scalar Square() const { return Mul(*this); }

  ECgFp5Scalar MontyMul(const ECgFp5Scalar& rhs) const {
    ECgFp5Scalar r;
    for (size_t i = 0; i < 5; ++i) {
      uint64_t m = rhs.limbs_[i];
      uint64_t f = static_cast<uint64_t>(
          (static_cast<unsigned __int128>(limbs_[0]) * m + r.limbs_[0]) * kN0I());
      uint64_t cc1 = 0, cc2 = 0;
      for (size_t j = 0; j < 5; ++j) {
        U128 z = U128::From64(limbs_[j]).Mul64(m).Add64(r.limbs_[j]).Add64(cc1);
        cc1 = z.hi;
        z = U128::From64(f).Mul64(kN().limbs_[j]).Add64(z.lo).Add64(cc2);
        cc2 = z.hi;
        if (j > 0) r.limbs_[j - 1] = z.lo;
      }
      r.limbs_[4] = cc1 + cc2;
    }
    auto [r2, borrow] = r.SubInner(kN());
    return Select(borrow, r2, r);  // if borrow: r else r2
  }

  std::array<uint8_t, 40> ToLittleEndianBytes() const {
    std::array<uint8_t, 40> out{};
    for (size_t i = 0; i < 5; ++i) {
      uint64_t v = limbs_[i];
      for (size_t j = 0; j < 8; ++j) {
        out[i * 8 + j] = static_cast<uint8_t>(v & 0xFF);
        v >>= 8;
      }
    }
    return out;
  }

  static ECgFp5Scalar FromLittleEndianBytes(const uint8_t* data, size_t len) {
    if (len != 40) throw std::runtime_error("invalid scalar byte length");
    std::array<uint64_t, 5> limbs{};
    for (size_t i = 0; i < 5; ++i) {
      uint64_t v = 0;
      for (size_t j = 0; j < 8; ++j) {
        v |= static_cast<uint64_t>(data[i * 8 + j]) << (8 * j);
      }
      limbs[i] = v;
    }
    return ECgFp5Scalar(limbs);
  }

  // Recode into signed digits for window width w (2..10).
  void RecodeSigned(std::vector<int32_t>& ss, int32_t w) const {
    if (w < 2 || w > 10) throw std::runtime_error("invalid window width");
    RecodeSignedFromLimbs(limbs_, ss, w);
  }

  static void RecodeSignedFromLimbs(const std::array<uint64_t, 5>& limbs, std::vector<int32_t>& ss,
                                    int32_t w) {
    std::fill(ss.begin(), ss.end(), 0);
    uint64_t acc = 0;
    int32_t acc_len = 0;
    size_t j = 0;
    uint32_t mw = (uint32_t(1) << w) - 1;
    uint32_t hw = uint32_t(1) << (w - 1);
    uint32_t cc = 0;
    std::vector<uint32_t> dbg_bb;
    for (size_t i = 0; i < ss.size(); ++i) {
      uint32_t bb;
      if (acc_len < w) {
        uint64_t nl = 0;
        if (j < limbs.size()) {
          nl = limbs[j];
          j++;
          bb = static_cast<uint32_t>((acc | (nl << acc_len)) & mw);
          acc = nl >> (w - acc_len);
        } else {
          bb = static_cast<uint32_t>(acc) & mw;
          acc = 0;
        }
        acc_len += 64 - w;
      } else {
        bb = static_cast<uint32_t>(acc) & mw;
        acc_len -= w;
        acc >>= w;
      }
      bb += cc;
      cc = (hw - bb) >> 31;
      ss[i] = static_cast<int32_t>(bb) - static_cast<int32_t>(cc << w);
      dbg_bb.push_back(bb);
    }
#if defined(POSEIDON_ECGFP5_DEBUG_RECODE)
    std::cerr << "RecodeSigned w=" << w << " limbs=";
    for (auto l : limbs) std::cerr << std::hex << l << " ";
    std::cerr << std::dec << "\n digits:";
    for (auto d : ss) std::cerr << " " << d;
    std::cerr << "\n bb:";
    for (auto b : dbg_bb) std::cerr << " " << b;
    std::cerr << "\n";
#endif
  }

 private:
  static ECgFp5Scalar kN() {
    return ECgFp5Scalar(std::array<uint64_t, 5>{0xE80FD996948BFFE1ULL, 0xE8885C39D724A09CULL,
                                                0x7FFFFFE6CFB80639ULL, 0x7FFFFFF100000016ULL,
                                                0x7FFFFFFD80000007ULL});
  }

  static constexpr uint64_t kN0I() { return 0xD78BEF72057B7BDFULL; }

  static ECgFp5Scalar kR2() {
    return ECgFp5Scalar(std::array<uint64_t, 5>{0xA01001DCE33DC739ULL, 0x6C3228D33F62ACCFULL,
                                                0xD1D796CC91CF8525ULL, 0xAADFFF5D1574C1D8ULL,
                                                0x4ACA13B28CA251F5ULL});
  }

  std::array<uint64_t, 5> limbs_;
};

// Curve constants
inline const GoldilocksQuintic& A_E() {
  static const GoldilocksQuintic a = GoldilocksQuintic::FromUint64Array({2, 0, 0, 0, 0});
  return a;
}
inline const GoldilocksQuintic& B_E() {
  static const GoldilocksQuintic b = GoldilocksQuintic::FromUint64Array({0, 263, 0, 0, 0});
  return b;
}
inline const GoldilocksQuintic& B_MUL2_E() {
  static const GoldilocksQuintic b = GoldilocksQuintic::FromUint64Array({0, 2 * 263, 0, 0, 0});
  return b;
}
inline const GoldilocksQuintic& B_MUL4_E() {
  static const GoldilocksQuintic b = GoldilocksQuintic::FromUint64Array({0, 4 * 263, 0, 0, 0});
  return b;
}
inline const GoldilocksQuintic& B_MUL16_E() {
  static const GoldilocksQuintic b = GoldilocksQuintic::FromUint64Array({0, 16 * 263, 0, 0, 0});
  return b;
}
inline const GoldilocksQuintic& FP5_TWO() {
  static const GoldilocksQuintic two = GoldilocksQuintic::FromUint64Array({2, 0, 0, 0, 0});
  return two;
}
inline const GoldilocksQuintic& A_WEIERSTRASS() {
  static const GoldilocksQuintic a =
      GoldilocksQuintic::FromUint64Array({6148914689804861439ULL, 263, 0, 0, 0});
  return a;
}

struct WeierstrassPoint {
  GoldilocksQuintic X;
  GoldilocksQuintic Y;
  bool IsInf{false};

  static WeierstrassPoint Generator() {
    return WeierstrassPoint{
        GoldilocksQuintic::FromUint64Array({11712523173042564207ULL, 14090224426659529053ULL,
                                            13197813503519687414ULL, 16280770174934269299ULL,
                                            15998333998318935536ULL}),
        GoldilocksQuintic::FromUint64Array({14639054205878357578ULL, 17426078571020221072ULL,
                                            2548978194165003307ULL, 8663895577921260088ULL,
                                            9793640284382595140ULL}),
        false};
  }

  static WeierstrassPoint Neutral() {
    return WeierstrassPoint{GoldilocksQuintic::Zero(), GoldilocksQuintic::Zero(), true};
  }

  bool Equals(const WeierstrassPoint& q) const {
    if (IsInf && q.IsInf) return true;
    return X == q.X && Y == q.Y;
  }

  GoldilocksQuintic Encode() const {
    auto inv3 = Goldilocks(3).inv();
    auto a_over_3 = A_E().mul_scalar(inv3);
    return Y * (a_over_3 - X).inv_or_zero();
  }
};

struct ECgFp5Point {
  GoldilocksQuintic x, z, u, t;

  ECgFp5Point()
      : x(GoldilocksQuintic::Zero()),
        z(GoldilocksQuintic::One()),
        u(GoldilocksQuintic::Zero()),
        t(GoldilocksQuintic::One()) {}
  ECgFp5Point(const GoldilocksQuintic& x_, const GoldilocksQuintic& z_, const GoldilocksQuintic& u_,
              const GoldilocksQuintic& t_)
      : x(x_), z(z_), u(u_), t(t_) {}

  static ECgFp5Point Neutral() { return ECgFp5Point(); }

  bool IsNeutral() const { return u.is_zero(); }

  bool Equals(const ECgFp5Point& rhs) const { return (u * rhs.t) == (rhs.u * t); }

  GoldilocksQuintic Encode() const { return t * u.inv_or_zero(); }

  static ECgFp5Point Generator() {
    return ECgFp5Point(GoldilocksQuintic::FromUint64Array(
                           {12883135586176881569ULL, 4356519642755055268ULL, 5248930565894896907ULL,
                            2165973894480315022ULL, 2448410071095648785ULL}),
                       GoldilocksQuintic::One(), GoldilocksQuintic::One(),
                       GoldilocksQuintic::FromUint64Array({4, 0, 0, 0, 0}));
  }

  ECgFp5Point Add(const ECgFp5Point& rhs) const;
  ECgFp5Point Double() const;
  ECgFp5Point Mul(const ECgFp5Scalar& s) const;
  void SetDouble();
  void SetMDouble(uint32_t n);
  ECgFp5Point AddAffine(const AffinePoint& rhs) const;
  std::vector<AffinePoint> MakeWindowAffine() const;
};

inline std::vector<AffinePoint> BatchToAffine(const std::vector<ECgFp5Point>& src);

inline std::pair<WeierstrassPoint, bool> DecodeFp5AsWeierstrass(const GoldilocksQuintic& w) {
  auto e = w.square() - A_E();
  auto delta = e.square() - B_MUL4_E();
  auto rOpt = delta.canonical_sqrt();
  bool success = rOpt.has_value();
  auto r = success ? *rOpt : GoldilocksQuintic::Zero();

  auto x1 = (e + r).mul_scalar(Goldilocks(2).inv());
  auto x2 = (e - r).mul_scalar(Goldilocks(2).inv());

  auto x = x1;
  auto x1Legendre = x1.legendre();
  if (x1Legendre.value() != Goldilocks::One().value()) {
    x = x2;
  }

  auto y = -(w * x);
  if (success) {
    auto inv3 = Goldilocks(3).inv();
    x = x + A_E().mul_scalar(inv3);
  } else {
    x = GoldilocksQuintic::Zero();
  }
  bool isInf = !success;
  if (success || w.is_zero()) {
    return {WeierstrassPoint{x, y, isInf}, true};
  }
  return {WeierstrassPoint{}, false};
}

inline WeierstrassPoint MulAdd2(const WeierstrassPoint& a, const WeierstrassPoint& b,
                                const ECgFp5Scalar& scalarA, const ECgFp5Scalar& scalarB);

inline bool CanBeDecodedIntoPoint(const GoldilocksQuintic& w) {
  // Value w can be decoded iff w==0 or (w^2 - a)^2 - 4*b is quadratic residue.
  auto e = w.square() - A_E();
  auto delta = e.square() - B_MUL4_E();
  auto deltaLegendre = delta.legendre();
  return w.is_zero() || deltaLegendre.value() == Goldilocks::One().value();
}

inline std::pair<ECgFp5Point, bool> Decode(const GoldilocksQuintic& w) {
  auto e = w.square() - A_E();
  auto delta = e.square() - B_MUL4_E();
  auto rOpt = delta.canonical_sqrt();
  bool c = rOpt.has_value();
  auto r = c ? *rOpt : GoldilocksQuintic::Zero();

  Goldilocks inv2 = Goldilocks(2).inv();
  auto x1 = (e + r).mul_scalar(inv2);
  auto x2 = (e - r).mul_scalar(inv2);
  auto x = x2;

  auto x1Legendre = x1.legendre();
  if (x1Legendre.value() != Goldilocks::One().value()) {
    x = x1;
  }

  if (!c) {
    x = GoldilocksQuintic::Zero();
  }
  auto z = GoldilocksQuintic::One();
  auto u = c ? GoldilocksQuintic::One() : GoldilocksQuintic::Zero();
  auto t = c ? w : GoldilocksQuintic::One();

  if (c || w.is_zero()) {
    return {ECgFp5Point{x, z, u, t}, true};
  }
  return {ECgFp5Point{}, false};
}

inline ECgFp5Point AffinePoint::ToPoint() const {
  return ECgFp5Point(x, GoldilocksQuintic::One(), u, GoldilocksQuintic::One());
}

// -------- Point arithmetic implementation --------

inline ECgFp5Point ECgFp5Point::Add(const ECgFp5Point& rhs) const {
  // cost: 10M
  const auto& x1 = x;
  const auto& z1 = z;
  const auto& u1 = u;
  const auto& t1 = t;

  const auto& x2 = rhs.x;
  const auto& z2 = rhs.z;
  const auto& u2 = rhs.u;
  const auto& t2 = rhs.t;

  auto t1v = x1 * x2;
  auto t2v = z1 * z2;
  auto t3 = u1 * u2;
  auto t4 = t1 * t2;
  auto t5 = (x1 + z1) * (x2 + z2) - (t1v + t2v);
  auto t6 = (u1 + t1) * (u2 + t2) - (t3 + t4);
  auto t7 = t1v + t2v * B_E();
  auto t8 = t4 * t7;
  auto t9 = t3 * (t5 * B_MUL2_E() + t7 + t7);
  auto t10 = (t4 + t3 + t3) * (t5 + t7);

  auto xNew = (t10 - t8) * B_E();
  auto zNew = t8 - t9;
  auto uNew = t6 * (t2v * B_E() - t1v);
  auto tNew = t8 + t9;

  return ECgFp5Point(xNew, zNew, uNew, tNew);
}

inline ECgFp5Point ECgFp5Point::AddAffine(const AffinePoint& rhs) const {
  // cost: 8M
  auto x1 = x;
  auto z1 = z;
  auto u1 = u;
  auto t1 = t;
  auto x2 = rhs.x;
  auto u2 = rhs.u;

  auto t1v = x1 * x2;
  auto t2 = z1;
  auto t3 = u1 * u2;
  auto t4 = t1;
  auto t5 = x1 + x2 * z1;
  auto t6 = u1 + u2 * t1;
  auto t7 = t1v + t2 * B_E();
  auto t8 = t4 * t7;
  auto t9 = t3 * (t5 * B_MUL2_E() + (t7 + t7));
  auto t10 = (t4 + (t3 + t3)) * (t5 + t7);

  return ECgFp5Point{(t10 - t8) * B_E(), t8 - t9, t6 * (t2 * B_E() - t1v), t8 + t9};
}

inline void ECgFp5Point::SetDouble() {
  auto x0 = x;
  auto z0 = z;
  auto u0 = u;
  auto t0 = t;

  auto t1 = z0 * t0;
  auto t2 = t1 * t0;
  auto x1 = t2.square();
  auto z1 = t1 * u0;
  auto t3 = u0.square();
  auto w1 = t2 - t3 * ((x0 + z0) + (x0 + z0));
  auto t4 = z1.square();

  x = t4 * B_MUL4_E();
  z = w1.square();
  u = (w1 + z1).square() - (t4 + z);
  t = (x1 + x1) - (t4 * GoldilocksQuintic::FromUint64Array({4, 0, 0, 0, 0}) + z);
}

inline ECgFp5Point ECgFp5Point::Double() const {
  ECgFp5Point p = *this;
  p.SetDouble();
  return p;
}

inline void ECgFp5Point::SetMDouble(uint32_t n) {
  if (n == 0) return;
  if (n == 1) {
    SetDouble();
    return;
  }

  auto x0 = x;
  auto z0 = z;
  auto u0 = u;
  auto t0 = t;

  auto t1 = z0 * t0;
  auto t2 = t1 * t0;
  auto x1 = t2.square();
  auto z1 = t1 * u0;
  auto t3 = u0.square();
  auto w1 = t2 - ((x0 + z0) + (x0 + z0)) * t3;
  auto t4 = w1.square();
  auto t5 = z1.square();
  auto x_cur = t5.square() * B_MUL16_E();
  auto w_cur = (x1 + x1) - (t5 * GoldilocksQuintic::FromUint64Array({4, 0, 0, 0, 0}) + t4);
  auto z_cur = (w1 + z1).square() - (t4 + t5);

  for (uint32_t i = 2; i < n; ++i) {
    t1 = z_cur.square();
    t2 = t1.square();
    t3 = w_cur.square();
    t4 = t3.square();
    t5 = (w_cur + z_cur).square() - (t1 + t3);
    z_cur = t5 * ((x_cur + t1) + (x_cur + t1) - t3);
    x_cur = t2 * t4 * B_MUL16_E();
    w_cur = -(t4 + t2 * (B_MUL4_E() - GoldilocksQuintic::FromUint64Array({4, 0, 0, 0, 0})));
  }

  t1 = w_cur.square();
  t2 = z_cur.square();
  t3 = (w_cur + z_cur).square() - (t1 + t2);
  auto w1_final = t1 - ((x_cur + t2) + (x_cur + t2));

  x = t3.square() * B_E();
  z = w1_final.square();
  u = t3 * w1_final;
  t = (t1 + t1) * (t1 - (t2 + t2)) - z;
}

inline ECgFp5Point ECgFp5Point::Mul(const ECgFp5Scalar& s) const {
  constexpr int WINDOW = 5;
  constexpr int WIN_SIZE = 1 << (WINDOW - 1);
  std::vector<ECgFp5Point> tmp(WIN_SIZE);
  tmp[0] = *this;
  for (int i = 1; i < WIN_SIZE; ++i) {
    if ((i & 1) == 0) {
      tmp[i] = tmp[i - 1].Add(*this);
    } else {
      tmp[i] = tmp[i >> 1].Double();
    }
  }
  std::vector<AffinePoint> win = BatchToAffine(tmp);

  std::vector<int32_t> digits((319 + WINDOW) / WINDOW);
  s.RecodeSigned(digits, WINDOW);
  ECgFp5Point acc = LookupVarTime(win, digits.back()).ToPoint();
  for (int i = static_cast<int>(digits.size()) - 2; i >= 0; --i) {
    acc.SetMDouble(WINDOW);
    int32_t d = digits[i];
    if (d != 0) {
      auto ap = Lookup(win, d);
      acc = acc.Add(ap.ToPoint());
    }
  }
  return acc;
}

// ---- Affine helpers ----
inline std::vector<AffinePoint> BatchToAffine(const std::vector<ECgFp5Point>& src) {
  const size_t n = src.size();
  if (n == 0) return {};
  if (n == 1) {
    const auto& p = src[0];
    auto m1 = (p.z * p.t).inv_or_zero();
    std::vector<AffinePoint> res(1);
    res[0] = AffinePoint{(p.x * p.t) * m1, (p.u * p.z) * m1};
    return res;
  }

  std::vector<AffinePoint> res(n);
  auto m = src[0].z * src[0].t;
  for (size_t i = 1; i < n; ++i) {
    auto x_acc = m;
    m = m * src[i].z;
    auto u_acc = m;
    m = m * src[i].t;
    res[i] = AffinePoint{x_acc, u_acc};
  }
  m = m.inv_or_zero();
  for (size_t i = n; i-- > 1;) {
    res[i].u = src[i].u * res[i].u * m;
    m = m * src[i].t;
    res[i].x = src[i].x * res[i].x * m;
    m = m * src[i].z;
  }
  res[0].u = src[0].u * src[0].z * m;
  m = m * src[0].t;
  res[0].x = src[0].x * m;
  return res;
}

inline std::vector<AffinePoint> ECgFp5Point::MakeWindowAffine() const {
  constexpr int WINDOW = 5;
  constexpr int WIN_SIZE = 1 << (WINDOW - 1);
  std::vector<ECgFp5Point> tmp(WIN_SIZE);
  tmp[0] = *this;
  for (int i = 1; i < WIN_SIZE; ++i) {
    if ((i & 1) == 0) {
      tmp[i] = tmp[i - 1].Add(*this);
    } else {
      tmp[i] = tmp[i >> 1].Double();
    }
  }
  return BatchToAffine(tmp);
}

// ---- Weierstrass operations ----
inline WeierstrassPoint WeierstrassAdd(const WeierstrassPoint& p, const WeierstrassPoint& q) {
  if (p.IsInf) return q;
  if (q.IsInf) return p;
  auto x1 = p.X;
  auto y1 = p.Y;
  auto x2 = q.X;
  auto y2 = q.Y;

  bool xSame = (x1 == x2);
  bool yDiff = !(y1 == y2);

  GoldilocksQuintic lambda0, lambda1;
  if (xSame) {
    lambda0 = x1.square().mul_scalar(Goldilocks(3)) + A_WEIERSTRASS();
    lambda1 = y1.mul_scalar(Goldilocks(2));
  } else {
    lambda0 = y2 - y1;
    lambda1 = x2 - x1;
  }
  auto lambda = lambda0 * lambda1.inv_or_zero();

  auto x3 = lambda.square() - x1 - x2;
  auto y3 = lambda * (x1 - x3) - y1;
  return WeierstrassPoint{x3, y3, xSame && yDiff};
}

inline WeierstrassPoint WeierstrassDouble(const WeierstrassPoint& p) {
  if (p.IsInf) return p;
  auto x = p.X;
  auto y = p.Y;

  auto lambda0 = x.square().mul_scalar(Goldilocks(3)) + A_WEIERSTRASS();
  auto lambda1 = y.mul_scalar(Goldilocks(2));
  auto lambda = lambda0 * lambda1.inv_or_zero();

  auto x2 = lambda.square() - x.mul_scalar(Goldilocks(2));
  auto y2 = lambda * (x - x2) - y;
  return WeierstrassPoint{x2, y2, false};
}

inline std::vector<WeierstrassPoint> PrecomputeWindow(const WeierstrassPoint& p,
                                                      uint32_t windowBits) {
  if (windowBits < 2) {
    throw std::runtime_error("windowBits must be >= 2");
  }
  std::vector<WeierstrassPoint> multiples;
  multiples.reserve(1u << windowBits);
  multiples.push_back(WeierstrassPoint::Neutral());
  multiples.push_back(p);
  multiples.push_back(WeierstrassDouble(p));
  for (uint32_t i = 3; i < (1u << windowBits); ++i) {
    multiples.push_back(WeierstrassAdd(p, multiples.back()));
  }
  return multiples;
}

inline WeierstrassPoint MulAdd2(const WeierstrassPoint& a, const WeierstrassPoint& b,
                                const ECgFp5Scalar& scalarA, const ECgFp5Scalar& scalarB) {
  auto aWindow = PrecomputeWindow(a, 4);
  auto bWindow = PrecomputeWindow(b, 4);
  auto aLimbs = scalarA.SplitTo4BitLimbs();
  auto bLimbs = scalarB.SplitTo4BitLimbs();
  size_t num = aLimbs.size();
  WeierstrassPoint res = WeierstrassAdd(aWindow[aLimbs[num - 1]], bWindow[bLimbs[num - 1]]);
  for (int i = static_cast<int>(num) - 2; i >= 0; --i) {
    for (int j = 0; j < 4; ++j) res = WeierstrassDouble(res);
    res = WeierstrassAdd(res, WeierstrassAdd(aWindow[aLimbs[i]], bWindow[bLimbs[i]]));
  }
  return res;
}

}  // namespace poseidon
