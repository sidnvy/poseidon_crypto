#include <gtest/gtest.h>

#include <array>
#include <cstdint>
#include <vector>

#include "poseidon/ecgfp5.h"

using poseidon::ECgFp5Scalar;

TEST(ECgFp5ScalarTest, Serdes) {
  ECgFp5Scalar s(6950590877883398434ULL, 17178336263794770543ULL,
                 11012823478139181320ULL, 16445091359523510936ULL,
                 5882925226143600273ULL);
  auto le = s.ToLittleEndianBytes();
  auto s2 = ECgFp5Scalar::FromLittleEndianBytes(le.data(), le.size());
  EXPECT_TRUE(s.Equals(s2));
}

TEST(ECgFp5ScalarTest, SplitTo4BitLimbs) {
  ECgFp5Scalar s(6950590877883398434ULL, 17178336263794770543ULL,
                 11012823478139181320ULL, 16445091359523510936ULL,
                 5882925226143600273ULL);
  auto limbs = s.SplitTo4BitLimbs();
  std::array<uint8_t, 80> expected{};
  expected[0] = 2;
  expected[1] = 2;
  expected[2] = 9;
  expected[3] = 7;
  expected[4] = 15;
  expected[5] = 4;
  expected[6] = 15;
  expected[7] = 13;
  expected[8] = 3;
  expected[9] = 9;
  expected[10] = 5;
  expected[11] = 7;
  expected[12] = 5;
  expected[13] = 7;
  expected[14] = 0;
  expected[15] = 6;
  expected[16] = 15;
  expected[17] = 6;
  expected[18] = 2;
  expected[19] = 12;
  expected[20] = 2;
  expected[21] = 11;
  expected[22] = 3;
  expected[23] = 3;
  expected[24] = 1;
  expected[25] = 13;
  expected[26] = 5;
  expected[27] = 11;
  expected[28] = 5;
  expected[29] = 6;
  expected[30] = 14;
  expected[31] = 14;
  expected[32] = 8;
  expected[33] = 0;
  expected[34] = 9;
  expected[35] = 5;
  expected[36] = 1;
  expected[37] = 9;
  expected[38] = 12;
  expected[39] = 13;
  expected[40] = 10;
  expected[41] = 9;
  expected[42] = 8;
  expected[43] = 6;
  expected[44] = 5;
  expected[45] = 13;
  expected[46] = 8;
  expected[47] = 9;
  expected[48] = 8;
  expected[49] = 9;
  expected[50] = 10;
  expected[51] = 9;
  expected[52] = 14;
  expected[53] = 3;
  expected[54] = 15;
  expected[55] = 2;
  expected[56] = 6;
  expected[57] = 7;
  expected[58] = 3;
  expected[59] = 11;
  expected[60] = 8;
  expected[61] = 3;
  expected[62] = 4;
  expected[63] = 14;
  expected[64] = 1;
  expected[65] = 9;
  expected[66] = 14;
  expected[67] = 4;
  expected[68] = 9;
  expected[69] = 7;
  expected[70] = 8;
  expected[71] = 15;
  expected[72] = 2;
  expected[73] = 5;
  expected[74] = 9;
  expected[75] = 5;
  expected[76] = 4;
  expected[77] = 10;
  expected[78] = 1;
  expected[79] = 5;

  for (size_t i = 0; i < expected.size(); ++i) {
    EXPECT_EQ(limbs[i], expected[i]) << "idx=" << i;
  }
}

TEST(ECgFp5ScalarTest, AddInner) {
  ECgFp5Scalar s1(0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
                  0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
                  0xFFFFFFFFFFFFFFFFULL);
  ECgFp5Scalar s2(0xFFFFFFFFFeeFFFULL, 12312321312ULL, 0xFFFFFFFFFFFFFFFFULL,
                  0xFFFFFFacdFFFFFULL, 0xbcaFFFFFFFFFFFFFULL);
  auto r = s1.AddInner(s2);
  ECgFp5Scalar expected(0xfffffffffeeffeULL, 0x2dddf1d20ULL,
                        0xffffffffffffffffULL, 0xffffffacdfffffULL,
                        0xbcafffffffffffffULL);
  EXPECT_TRUE(r.Equals(expected));
}

TEST(ECgFp5ScalarTest, SubInner) {
  ECgFp5Scalar zero;
  ECgFp5Scalar all1(0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
                    0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
                    0xFFFFFFFFFFFFFFFFULL);
  auto [res, carry] = zero.SubInner(all1);
  ECgFp5Scalar expected(1, 0, 0, 0, 0);
  EXPECT_TRUE(res.Equals(expected));
  EXPECT_TRUE(carry);
}

TEST(ECgFp5ScalarTest, AddSub) {
  ECgFp5Scalar a(1, 2, 0, 0, 0);
  ECgFp5Scalar b(0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
                 0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
                 0xFFFFFFFFFFFFFFFFULL);
  auto res = a.Sub(b);
  std::array<uint64_t, 5> expected = {0xe80fd996948bffe3ULL, 0xe8885c39d724a09eULL,
                                      0x7fffffe6cfb80639ULL, 0x7ffffff100000016ULL,
                                      0x7ffffffd80000007ULL};
  auto rlimbs = res.limbs();
  for (size_t i = 0; i < 5; ++i) {
    EXPECT_EQ(rlimbs[i], expected[i]) << "idx=" << i;
  }
}

TEST(ECgFp5ScalarTest, Select) {
  ECgFp5Scalar a0(1, 2, 3, 4, 5);
  ECgFp5Scalar a1(0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFEULL,
                  0xFFFFFFFFFFFFFFFDULL, 0xFFFFFFFFFFFFFFFCULL,
                  0xFFFFFFFFFFFFFFFBULL);
  auto r0 = ECgFp5Scalar::Select(false, a0, a1);
  EXPECT_TRUE(r0.Equals(a0));
  auto r1 = ECgFp5Scalar::Select(true, a0, a1);
  EXPECT_TRUE(r1.Equals(a1));
}

TEST(ECgFp5ScalarTest, MontyMulAndMul) {
  ECgFp5Scalar s1(1, 2, 3, 4, 5);
  ECgFp5Scalar s2(0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
                  0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
                  0xFFFFFFFFFFFFFFFFULL);
  auto r = s1.MontyMul(s2);
  std::array<uint64_t, 5> expected = {10974894505036100890ULL, 7458803775930281466ULL,
                                      744239893213209819ULL, 3396127080529349464ULL,
                                      5979369289905897562ULL};
  auto rlimbs = r.limbs();
  for (size_t i = 0; i < 5; ++i) EXPECT_EQ(rlimbs[i], expected[i]) << "idx=" << i;

  ECgFp5Scalar s_all(0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
                     0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL,
                     0xFFFFFFFFFFFFFFFFULL);
  auto r2 = s_all.Mul(s_all);
  std::array<uint64_t, 5> expected2 = {471447996674510360ULL, 3520142298321118626ULL,
                                       17240611161823899731ULL, 5610669884293437850ULL,
                                       1193611606749909414ULL};
  auto r2limbs = r2.limbs();
  for (size_t i = 0; i < 5; ++i) EXPECT_EQ(r2limbs[i], expected2[i]) << "idx=" << i;
}

TEST(ECgFp5ScalarTest, RecodeSigned) {
  std::vector<int32_t> ss(50);
  ECgFp5Scalar s(poseidon::Goldilocks::kMod - 1, poseidon::Goldilocks::kMod - 2,
                 poseidon::Goldilocks::kMod - 3, 0xFFFFFFFFFFFFFFFFULL,
                 poseidon::Goldilocks::kMod - 5);
  s.RecodeSigned(ss, 5);
  std::map<int, int32_t> expected = {{6, -4}, {19, -2}, {25, -8}, {32, -1}};
  for (size_t i = 0; i < ss.size(); ++i) {
    auto it = expected.find(static_cast<int>(i));
    if (it != expected.end()) {
      EXPECT_EQ(ss[i], it->second) << "idx=" << i;
    } else {
      EXPECT_EQ(ss[i], 0) << "idx=" << i;
    }
  }
}

