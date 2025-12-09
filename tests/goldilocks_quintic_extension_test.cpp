#include "poseidon/goldilocks_quintic_extension.h"

#include <gtest/gtest.h>

#include <array>

using poseidon::Goldilocks;
using poseidon::GoldilocksQuintic;

TEST(GoldilocksQuinticTest, BasicOps) {
  auto a = GoldilocksQuintic::FromUint64Array({1, 2, 3, 4, 5});
  auto b = GoldilocksQuintic::FromUint64Array({5, 4, 3, 2, 1});
  auto c = a + b;
  auto limbs = c.limbs();
  EXPECT_EQ(limbs[0].value(), 6u);
  EXPECT_EQ(limbs[1].value(), 6u);
  EXPECT_EQ(limbs[2].value(), 6u);
  EXPECT_EQ(limbs[3].value(), 6u);
  EXPECT_EQ(limbs[4].value(), 6u);
}

TEST(GoldilocksQuinticTest, MulIdentity) {
  auto a = GoldilocksQuintic::FromUint64Array({1, 2, 3, 4, 5});
  auto b = GoldilocksQuintic::One();
  auto c = a * b;
  EXPECT_EQ(c, a);
}

TEST(GoldilocksQuinticTest, AddSubMulSquareVectors) {
  GoldilocksQuintic val1 = GoldilocksQuintic::FromUint64Array(
      {0x1234567890ABCDEFULL, 0x0FEDCBA987654321ULL, 0x1122334455667788ULL, 0x8877665544332211ULL,
       0xAABBCCDDEEFF0011ULL});
  GoldilocksQuintic val2 = GoldilocksQuintic::FromUint64Array(
      {0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
       0xFFFFFFFFFFFFFFFFULL});

  auto add = val1 + val2;
  std::array<uint64_t, 5> expected_add = {1311768471589866989ULL, 1147797413325783839ULL,
                                          1234605620731475846ULL, 9833440832084189711ULL,
                                          12302652064957136911ULL};
  auto add_limbs = add.limbs();
  for (size_t i = 0; i < 5; ++i) {
    EXPECT_EQ(add_limbs[i].value(), expected_add[i]) << "idx=" << i;
  }

  auto sub = val1 - val2;
  std::array<uint64_t, 5> expected_sub = {1311768462999932401ULL, 1147797404735849251ULL,
                                          1234605612141541258ULL, 9833440823494255123ULL,
                                          12302652056367202323ULL};
  auto sub_limbs = sub.limbs();
  for (size_t i = 0; i < 5; ++i) {
    EXPECT_EQ(sub_limbs[i].value(), expected_sub[i]) << "idx=" << i;
  }

  auto mul = val1 * val2;
  std::array<uint64_t, 5> expected_mul = {12801331769143413385ULL, 14031114708135177824ULL,
                                          4192851210753422088ULL, 14031114723597060086ULL,
                                          4193451712464626164ULL};
  auto mul_limbs = mul.limbs();
  for (size_t i = 0; i < 5; ++i) {
    EXPECT_EQ(mul_limbs[i].value(), expected_mul[i]) << "idx=" << i;
  }

  auto sq = val1.square();
  std::array<uint64_t, 5> expected_sq = {2711468769317614959ULL, 15562737284369360677ULL,
                                         48874032493986270ULL, 11211402278708723253ULL,
                                         2864528669572451733ULL};
  auto sq_limbs = sq.limbs();
  for (size_t i = 0; i < 5; ++i) {
    EXPECT_EQ(sq_limbs[i].value(), expected_sq[i]) << "idx=" << i;
  }
}

TEST(GoldilocksQuinticTest, RepeatedFrobeniusMatchesGo) {
  // val from Go test
  GoldilocksQuintic val = GoldilocksQuintic::FromUint64Array(
      {0x1234567890ABCDEFULL, 0x0FEDCBA987654321ULL, 0x1122334455667788ULL, 0x8877665544332211ULL,
       0xAABBCCDDEEFF0011ULL});

  auto res = val.repeated_frobenius(1);

  std::array<uint64_t, 5> expected_limbs = {1311768467294899695ULL, 5234265561494296110ULL,
                                            6204816484784411482ULL, 8858034429214283719ULL,
                                            17855579289599571296ULL};

  auto res_limbs = res.limbs();
  for (size_t i = 0; i < 5; ++i) {
    EXPECT_EQ(res_limbs[i].value(), expected_limbs[i]) << "idx=" << i;
  }
}

TEST(GoldilocksQuinticTest, TryInverseMatchesGo) {
  GoldilocksQuintic val = GoldilocksQuintic::FromUint64Array(
      {0x1234567890ABCDEFULL, 0x0FEDCBA987654321ULL, 0x1122334455667788ULL, 0x8877665544332211ULL,
       0xAABBCCDDEEFF0011ULL});

  auto result = val.inv_or_zero();

  std::array<uint64_t, 5> expected_limbs = {10760985268447604442ULL, 1770001646280707407ULL,
                                            826117924202660585ULL, 45414427571889187ULL,
                                            8256636258983026155ULL};

  auto res_limbs = result.limbs();
  for (size_t i = 0; i < 5; ++i) {
    EXPECT_EQ(res_limbs[i].value(), expected_limbs[i]) << "idx=" << i;
  }
}

TEST(GoldilocksQuinticTest, CanonicalSqrtMatchesGo) {
  // This test implicitly covers Sgn0 logic which is used inside CanonicalSqrt
  // Input x from Go TestSqrtFunctions
  GoldilocksQuintic x = GoldilocksQuintic::FromUint64Array(
      {17397692312497920520ULL, 4597259071399531684ULL, 15835726694542307225ULL,
       16979717054676631815ULL, 12876043227925845432ULL});

  std::array<uint64_t, 5> expected_limbs = {16260118390353633405ULL, 2204473665618140400ULL,
                                            10421517006653550782ULL, 4618467884536173852ULL,
                                            15556190572415033139ULL};

  auto result_opt = x.canonical_sqrt();
  ASSERT_TRUE(result_opt.has_value());
  auto result = *result_opt;

  auto res_limbs = result.limbs();
  for (size_t i = 0; i < 5; ++i) {
    EXPECT_EQ(res_limbs[i].value(), expected_limbs[i]) << "idx=" << i;
  }

  // Also verify Sqrt (non-canonical) returns same result or its negation
  auto res2_opt = x.sqrt();
  ASSERT_TRUE(res2_opt.has_value());
  auto res2 = *res2_opt;

  // In the Go test, both CanonicalSqrt and Sqrt return the same expected value
  // for this specific input.
  auto res2_limbs = res2.limbs();
  for (size_t i = 0; i < 5; ++i) {
    EXPECT_EQ(res2_limbs[i].value(), expected_limbs[i]) << "idx=" << i;
  }
}

TEST(GoldilocksQuinticTest, SqrtNonExistentMatchesGo) {
  GoldilocksQuintic val = GoldilocksQuintic::FromUint64Array(
      {3558249639744866495ULL, 2615658757916804776ULL, 14375546700029059319ULL,
       16160052538060569780ULL, 8366525948816396307ULL});

  auto res_opt = val.sqrt();
  EXPECT_FALSE(res_opt.has_value());
}

TEST(GoldilocksQuinticTest, LegendreMatchesGo) {
  // Test zero
  EXPECT_EQ(GoldilocksQuintic::Zero().legendre().value(), 0u);

  // Test non-squares
  for (int i = 0; i < 32; ++i) {
    GoldilocksQuintic x;
    // Find a non-square
    while (true) {
      // Simple distinct inputs based on i to avoid needing a complex RNG here
      // or just incrementing.
      // Ideally we'd use random sampling, but deterministic pseudo-random is
      // fine provided we actually hit non-squares. Let's use a simple LCG-like
      // generation for deterministic testing.
      static uint64_t seed = 987654321 + i * 73;
      seed = seed * 6364136223846793005ULL + 1;

      std::array<uint64_t, 5> limbs;
      for (int j = 0; j < 5; ++j) {
        seed = seed * 6364136223846793005ULL + 1;
        limbs[j] = seed;
      }
      x = GoldilocksQuintic::FromUint64Array(limbs);
      if (!x.sqrt().has_value()) break;
    }

    EXPECT_EQ(x.legendre().value(),
              Goldilocks(Goldilocks::kMod - 1).value());  // -1
  }

  // Test squares
  for (int i = 0; i < 32; ++i) {
    static uint64_t seed = 123456789 + i * 97;
    std::array<uint64_t, 5> limbs;
    for (int j = 0; j < 5; ++j) {
      seed = seed * 6364136223846793005ULL + 1;
      limbs[j] = seed;
    }
    auto x = GoldilocksQuintic::FromUint64Array(limbs);
    auto sq = x.square();
    EXPECT_EQ(sq.legendre().value(), 1u);
  }
}
