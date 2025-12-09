#include <gtest/gtest.h>

#include <limits>
#include <random>

#include "poseidon/schnorr.h"

using poseidon::ECgFp5Scalar;
using poseidon::Goldilocks;
using poseidon::GoldilocksQuintic;
using poseidon::SchnorrPkFromSk;
using poseidon::SchnorrSignHashedMessage;
using poseidon::SchnorrSignHashedMessageWithK;
using poseidon::SchnorrSignature;
using poseidon::SampleScalarCrypto;
using poseidon::Validate;
using poseidon::IsSchnorrSignatureValid;

namespace {

GoldilocksQuintic Gq(const std::array<uint64_t, 5>& limbs) {
  return GoldilocksQuintic::FromUint64Array(limbs);
}

std::vector<Goldilocks> RandGoldilocksVec(size_t n, uint64_t seed = std::random_device{}()) {
  std::mt19937_64 gen(seed);
  std::uniform_int_distribution<uint64_t> dist(0, std::numeric_limits<uint64_t>::max());
  std::vector<Goldilocks> out(n);
  for (size_t i = 0; i < n; ++i) out[i] = Goldilocks(dist(gen));
  return out;
}

}  // namespace

TEST(SchnorrTest, SignAndVerifyRandom) {
  auto sk = SampleScalarCrypto();
  auto msg = RandGoldilocksVec(244);
  auto hashed = poseidon::poseidon2::HashToQuinticExtension(msg);
  auto k = SampleScalarCrypto();

  auto sig = SchnorrSignHashedMessageWithK(hashed, sk, k);
  auto pk = SchnorrPkFromSk(sk);
  EXPECT_TRUE(IsSchnorrSignatureValid(pk, hashed, sig));
}

TEST(SchnorrTest, ComparativeVectors) {
  std::array<ECgFp5Scalar, 3> sks = {
      ECgFp5Scalar(std::array<uint64_t, 5>{12235002942052073545ULL, 1175977464658719998ULL,
                                           8536934969147463310ULL, 6524687619313720391ULL,
                                           2922072024880609112ULL}),
      ECgFp5Scalar(std::array<uint64_t, 5>{14609471659974493146ULL, 15558617123161593410ULL,
                                           853367204868339037ULL, 17594253198278631904ULL,
                                           368396584122947478ULL}),
      ECgFp5Scalar(std::array<uint64_t, 5>{846395111423676945ULL, 1354180063821346280ULL,
                                           5751371120309175011ULL, 4898038106472090654ULL,
                                           1076345918732914302ULL})};

  std::array<GoldilocksQuintic, 3> hashedMessages = {
      Gq({8398652514106806347ULL, 11069112711939986896ULL, 9732488227085561369ULL,
          18076754337204438535ULL, 17155407358725346236ULL}),
      Gq({14569490467507212064ULL, 2707063505563578676ULL, 7506743487465742335ULL,
          12569771346154554175ULL, 4305083698940175790ULL}),
      Gq({17529153479246803593ULL, 1743712677205511695ULL, 4834285972617397460ULL,
          5486672566342530358ULL, 7254989001695704129ULL})};

  std::array<ECgFp5Scalar, 3> ks = {
      ECgFp5Scalar(std::array<uint64_t, 5>{5245666847777449560ULL, 15178169970799106939ULL,
                                           4403065012435293749ULL, 15306540389399388999ULL,
                                           8935555081913173844ULL}),
      ECgFp5Scalar(std::array<uint64_t, 5>{1980123857560067020ULL, 10696795398834097509ULL,
                                           3211831869376171671ULL, 6194822139276031840ULL,
                                           3482023782412490864ULL}),
      ECgFp5Scalar(std::array<uint64_t, 5>{10299597990997564957ULL, 8547298489021408803ULL,
                                           12250978550108858722ULL, 5282281975236198197ULL,
                                           5328603554431393061ULL})};

  std::array<std::array<uint64_t, 5>, 3> expectedS = {{
      {6950590877883398434ULL, 17178336263794770543ULL, 11012823478139181320ULL,
       16445091359523510936ULL, 5882925226143600273ULL},
      {15189311883262425203ULL, 16924634885527914505ULL, 11098200095411565797ULL,
       11441434601417451505ULL, 2245797172600273048ULL},
      {1747989245728027396ULL, 18083435619737379521ULL, 18276259610811995786ULL,
       15101757397705334408ULL, 5007814817019340642ULL},
  }};

  std::array<std::array<uint64_t, 5>, 3> expectedE = {{
      {4544744459434870309ULL, 4180764085957612004ULL, 3024669018778978615ULL,
       15433417688859446606ULL, 6775027260348937828ULL},
      {4905460437060282008ULL, 9275377852059362729ULL, 10383772785796962929ULL,
       6858067464918579610ULL, 7078247668913970626ULL},
      {4911725746357568132ULL, 12205663641120664338ULL, 16433506899074513700ULL,
       14763562571101437023ULL, 2547950465160283358ULL},
  }};

  for (size_t i = 0; i < sks.size(); ++i) {
    auto sig = SchnorrSignHashedMessageWithK(hashedMessages[i], sks[i], ks[i]);
    auto s_limbs = sig.s.limbs();
    auto e_limbs = sig.e.limbs();
    for (size_t j = 0; j < 5; ++j) {
      EXPECT_EQ(s_limbs[j], expectedS[i][j]);
      EXPECT_EQ(e_limbs[j], expectedE[i][j]);
    }
    auto pk = SchnorrPkFromSk(sks[i]);
    EXPECT_TRUE(IsSchnorrSignatureValid(pk, hashedMessages[i], sig));
  }
}

TEST(SchnorrTest, BytesRoundtrip) {
  auto sk = SampleScalarCrypto();
  auto msg = RandGoldilocksVec(244);
  auto hashed = poseidon::poseidon2::HashToQuinticExtension(msg);

  auto sig = SchnorrSignHashedMessage(hashed, sk);
  auto sig_bytes_arr = sig.ToBytes();
  std::vector<uint8_t> sig_bytes(sig_bytes_arr.begin(), sig_bytes_arr.end());
  auto sig2_opt = SchnorrSignature::FromBytes(sig_bytes);
  ASSERT_TRUE(sig2_opt.has_value());
  auto sig2 = *sig2_opt;
  EXPECT_TRUE(sig2.s.Equals(sig.s));
  EXPECT_TRUE(sig2.e.Equals(sig.e));

  auto pk = SchnorrPkFromSk(sk);
  auto pk_bytes = pk.to_little_endian();
  auto hm_bytes = hashed.to_little_endian();
  std::vector<uint8_t> pk_vec(pk_bytes.begin(), pk_bytes.end());
  std::vector<uint8_t> hm_vec(hm_bytes.begin(), hm_bytes.end());
  EXPECT_TRUE(Validate(pk_vec, hm_vec, sig_bytes));
}

