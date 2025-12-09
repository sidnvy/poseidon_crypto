// Schnorr signature over ECgFp5 (header-only target).
#pragma once

#include <array>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include <openssl/rand.h>

#include "poseidon/ecgfp5.h"
#include "poseidon/goldilocks_quintic_extension.h"
#include "poseidon/poseidon2_hash.h"

namespace poseidon {

struct SchnorrSignature {
  ECgFp5Scalar s;
  ECgFp5Scalar e;

  using NumericalSignature = std::array<uint64_t, 10>;

  NumericalSignature ToNumericalSignature() const {
    return {s.limbs()[0], s.limbs()[1], s.limbs()[2], s.limbs()[3], s.limbs()[4],
            e.limbs()[0], e.limbs()[1], e.limbs()[2], e.limbs()[3], e.limbs()[4]};
  }

  std::array<uint8_t, 80> ToBytes() const {
    auto sb = s.ToLittleEndianBytes();
    auto eb = e.ToLittleEndianBytes();
    std::array<uint8_t, 80> out{};
    std::copy(sb.begin(), sb.end(), out.begin());
    std::copy(eb.begin(), eb.end(), out.begin() + 40);
    return out;
  }

  static std::optional<SchnorrSignature> FromBytes(const std::vector<uint8_t>& b) {
    if (b.size() != 80) return std::nullopt;
    ECgFp5Scalar s = ECgFp5Scalar::FromLittleEndianBytes(b.data(), 40);
    ECgFp5Scalar e = ECgFp5Scalar::FromLittleEndianBytes(b.data() + 40, 40);
    return SchnorrSignature{s, e};
  }
};

inline const SchnorrSignature& ZeroSig() {
  static const SchnorrSignature z{ECgFp5Scalar::Zero(), ECgFp5Scalar::Zero()};
  return z;
}

inline std::array<uint64_t, 5> OrderLimbs() {
  return {0xE80FD996948BFFE1ULL, 0xE8885C39D724A09CULL, 0x7FFFFFE6CFB80639ULL,
          0x7FFFFFF100000016ULL, 0x7FFFFFFD80000007ULL};
}

inline int CmpLimbs(const std::array<uint64_t, 5>& a, const std::array<uint64_t, 5>& b) {
  for (int i = 4; i >= 0; --i) {
    if (a[static_cast<size_t>(i)] < b[static_cast<size_t>(i)]) return -1;
    if (a[static_cast<size_t>(i)] > b[static_cast<size_t>(i)]) return 1;
  }
  return 0;
}

inline std::array<uint64_t, 5> SubLimbs(const std::array<uint64_t, 5>& a,
                                        const std::array<uint64_t, 5>& b) {
  std::array<uint64_t, 5> r{};
  uint64_t borrow = 0;
  for (size_t i = 0; i < 5; ++i) {
    unsigned __int128 lhs = static_cast<unsigned __int128>(a[i]);
    unsigned __int128 rhs = static_cast<unsigned __int128>(b[i]) + borrow;
    unsigned __int128 d = lhs - rhs;
    r[i] = static_cast<uint64_t>(d);
    borrow = (lhs < rhs) ? 1 : 0;
  }
  return r;
}

inline std::array<uint64_t, 5> ReduceOrder(std::array<uint64_t, 5> limbs) {
  auto order = OrderLimbs();
  while (CmpLimbs(limbs, order) >= 0) {
    limbs = SubLimbs(limbs, order);
  }
  return limbs;
}

inline ECgFp5Scalar FromGfp5(const GoldilocksQuintic& fp5) {
  auto limbs = fp5.limbs();
  std::array<uint64_t, 5> v{limbs[0].canonical(), limbs[1].canonical(), limbs[2].canonical(),
                            limbs[3].canonical(), limbs[4].canonical()};
  return ECgFp5Scalar(ReduceOrder(v));
}

inline void SecureRandomBytes(uint8_t* out, size_t len) {
  if (RAND_bytes(out, static_cast<int>(len)) != 1) {
    throw std::runtime_error("RAND_bytes failed");
  }
}

inline ECgFp5Scalar SampleScalarCrypto() {
  while (true) {
    std::array<uint64_t, 5> v{};
    SecureRandomBytes(reinterpret_cast<uint8_t*>(v.data()), v.size() * sizeof(uint64_t));
    v = ReduceOrder(v);
    if (v != std::array<uint64_t, 5>{0, 0, 0, 0, 0}) return ECgFp5Scalar(v);
  }
}

inline GoldilocksQuintic SchnorrPkFromSk(const ECgFp5Scalar& sk) {
  return ECgFp5Point::Generator().Mul(sk).Encode();
}

inline SchnorrSignature SchnorrSignHashedMessageWithK(const GoldilocksQuintic& hashed_msg,
                                                      const ECgFp5Scalar& sk,
                                                      const ECgFp5Scalar& k) {
  auto r = ECgFp5Point::Generator().Mul(k).Encode();
  std::vector<Goldilocks> pre(10);
  auto r_limbs = r.limbs();
  auto h_limbs = hashed_msg.limbs();
  for (size_t i = 0; i < 5; ++i) pre[i] = r_limbs[i];
  for (size_t i = 0; i < 5; ++i) pre[5 + i] = h_limbs[i];
  auto e_fp5 = poseidon2::HashToQuinticExtension(pre);
  ECgFp5Scalar e = FromGfp5(e_fp5);
  ECgFp5Scalar s = k.Sub(e.Mul(sk));
  return SchnorrSignature{s, e};
}

inline SchnorrSignature SchnorrSignHashedMessage(const GoldilocksQuintic& hashed_msg,
                                                 const ECgFp5Scalar& sk) {
  ECgFp5Scalar k = SampleScalarCrypto();
  return SchnorrSignHashedMessageWithK(hashed_msg, sk, k);
}

inline bool IsSchnorrSignatureValid(const GoldilocksQuintic& pk,
                                    const GoldilocksQuintic& hashed_msg,
                                    const SchnorrSignature& sig) {
  auto pk_ws = DecodeFp5AsWeierstrass(pk);
  if (!pk_ws.second) return false;
  auto r_v = MulAdd2(WeierstrassPoint::Generator(), pk_ws.first, sig.s, sig.e).Encode();

  std::vector<Goldilocks> pre(10);
  auto rv_limbs = r_v.limbs();
  auto h_limbs = hashed_msg.limbs();
  for (size_t i = 0; i < 5; ++i) pre[i] = rv_limbs[i];
  for (size_t i = 0; i < 5; ++i) pre[5 + i] = h_limbs[i];
  auto e_v_fp5 = poseidon2::HashToQuinticExtension(pre);
  ECgFp5Scalar e_v = FromGfp5(e_v_fp5);
  return e_v.Equals(sig.e);
}

inline bool Validate(const std::vector<uint8_t>& pk_bytes,
                     const std::vector<uint8_t>& hashed_msg_bytes,
                     const std::vector<uint8_t>& sig_bytes) {
    if (pk_bytes.size() != GoldilocksQuintic::kBytes ||
        hashed_msg_bytes.size() != GoldilocksQuintic::kBytes || sig_bytes.size() != 80) {
      return false;
    }
    std::array<uint8_t, GoldilocksQuintic::kBytes> pk_arr{};
    std::array<uint8_t, GoldilocksQuintic::kBytes> hm_arr{};
    std::copy(pk_bytes.begin(), pk_bytes.end(), pk_arr.begin());
    std::copy(hashed_msg_bytes.begin(), hashed_msg_bytes.end(), hm_arr.begin());
    auto pk_opt = GoldilocksQuintic::FromCanonicalLittleEndian(pk_arr);
    if (!pk_opt.has_value()) return false;
    auto hm_opt = GoldilocksQuintic::FromCanonicalLittleEndian(hm_arr);
    if (!hm_opt.has_value()) return false;
    auto sig_opt = SchnorrSignature::FromBytes(sig_bytes);
    if (!sig_opt.has_value()) return false;
    return IsSchnorrSignatureValid(*pk_opt, *hm_opt, *sig_opt);
}

}  // namespace poseidon

