#include <gtest/gtest.h>

#include <array>

#include "poseidon/goldilocks_quintic_extension.h"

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
      {0x1234567890ABCDEFULL, 0x0FEDCBA987654321ULL, 0x1122334455667788ULL,
       0x8877665544332211ULL, 0xAABBCCDDEEFF0011ULL});
  GoldilocksQuintic val2 = GoldilocksQuintic::FromUint64Array(
      {0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
       0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL});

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

