#include "poseidon/goldilocks.h"

#include <gtest/gtest.h>

#include <array>
#include <cstdint>
#include <random>
#include <vector>

using poseidon::Goldilocks;

namespace {
constexpr uint64_t ORDER = 0xffffffff00000001ULL;

uint64_t SumMod(uint64_t a, uint64_t b) {
  __uint128_t s = static_cast<__uint128_t>(a) + b;
  s %= ORDER;
  return static_cast<uint64_t>(s);
}

uint64_t SubMod(uint64_t a, uint64_t b) {
  __int128_t d = static_cast<__int128_t>(a) - static_cast<__int128_t>(b);
  d %= static_cast<__int128_t>(ORDER);
  if (d < 0) d += ORDER;
  return static_cast<uint64_t>(d);
}

uint64_t MulMod(uint64_t a, uint64_t b) {
  __uint128_t p = static_cast<__uint128_t>(a) * b;
  p %= ORDER;
  return static_cast<uint64_t>(p);
}

uint64_t NegMod(uint64_t a) { return a == 0 ? 0 : ORDER - a; }

const std::vector<uint64_t> kInputs = {0,
                                       1,
                                       2,
                                       3,
                                       4,
                                       5,
                                       6,
                                       7,
                                       8,
                                       9,
                                       2147483638,
                                       2147483639,
                                       2147483640,
                                       2147483641,
                                       2147483642,
                                       2147483643,
                                       2147483644,
                                       2147483645,
                                       2147483646,
                                       2147483647,
                                       2147483648,
                                       2147483649,
                                       2147483650,
                                       2147483651,
                                       2147483652,
                                       2147483653,
                                       2147483654,
                                       2147483655,
                                       2147483656,
                                       2147483657,
                                       4294967286,
                                       4294967287,
                                       4294967288,
                                       4294967289,
                                       4294967290,
                                       4294967291,
                                       4294967292,
                                       4294967293,
                                       4294967294,
                                       4294967295,
                                       4294967296,
                                       4294967297,
                                       4294967298,
                                       4294967299,
                                       4294967300,
                                       4294967301,
                                       4294967302,
                                       4294967303,
                                       4294967304,
                                       4294967305,
                                       9223372036854775798ULL,
                                       9223372036854775799ULL,
                                       9223372036854775800ULL,
                                       9223372036854775801ULL,
                                       9223372036854775802ULL,
                                       9223372036854775803ULL,
                                       9223372036854775804ULL,
                                       9223372036854775805ULL,
                                       9223372036854775806ULL,
                                       9223372036854775807ULL,
                                       9223372036854775808ULL,
                                       9223372036854775809ULL,
                                       9223372036854775810ULL,
                                       9223372036854775811ULL,
                                       9223372036854775812ULL,
                                       9223372036854775813ULL,
                                       9223372036854775814ULL,
                                       9223372036854775815ULL,
                                       9223372036854775816ULL,
                                       9223372036854775817ULL,
                                       18446744069414584311ULL,
                                       18446744069414584312ULL,
                                       18446744069414584313ULL,
                                       18446744069414584314ULL,
                                       18446744069414584315ULL,
                                       18446744069414584316ULL,
                                       18446744069414584317ULL,
                                       18446744069414584318ULL,
                                       18446744069414584319ULL,
                                       18446744069414584320ULL};
}  // namespace

TEST(GoldilocksTest, BasicOps) {
  Goldilocks a(5);
  Goldilocks b(7);
  EXPECT_EQ((a + b).value(), 12u);
  EXPECT_EQ((b - a).value(), 2u);
  EXPECT_EQ((a * b).value(), 35u);
  EXPECT_EQ(a.square().value(), 25u);
}

TEST(GoldilocksTest, Inverse) {
  Goldilocks a(12345);
  Goldilocks inv = a.inv();
  EXPECT_EQ((a * inv).value(), Goldilocks::One().value());
}

TEST(GoldilocksTest, BytesRoundtrip) {
  std::mt19937_64 rng(123);
  for (int i = 0; i < 20; ++i) {
    uint64_t r = rng();
    Goldilocks g(r);
    auto le = g.to_little_endian();
    Goldilocks g2 = Goldilocks::from_little_endian(le.data(), le.size());
    EXPECT_EQ(g.value(), g2.value());
    std::array<uint8_t, 8> expect{};
    for (size_t j = 0; j < 8; ++j) expect[j] = static_cast<uint8_t>((r >> (8 * j)) & 0xFF);
    EXPECT_EQ(le, expect);
  }
}

TEST(GoldilocksTest, AddMatchesMod) {
  for (auto lhs : kInputs) {
    for (auto rhs : kInputs) {
      Goldilocks a(lhs), b(rhs);
      auto sum = (a + b).value();
      auto expected = SumMod(lhs, rhs);
      ASSERT_EQ(sum, expected);
    }
  }
}

TEST(GoldilocksTest, SubMatchesMod) {
  for (auto lhs : kInputs) {
    for (auto rhs : kInputs) {
      Goldilocks a(lhs), b(rhs);
      auto diff = (a - b).value();
      auto expected = SubMod(lhs, rhs);
      ASSERT_EQ(diff, expected);
    }
  }
}

TEST(GoldilocksTest, MulMatchesMod) {
  for (auto lhs : kInputs) {
    for (auto rhs : kInputs) {
      Goldilocks a(lhs), b(rhs);
      auto prod = (a * b).value();
      auto expected = MulMod(lhs, rhs);
      ASSERT_EQ(prod, expected);
    }
  }
}

TEST(GoldilocksTest, NegMatchesMod) {
  for (auto lhs : kInputs) {
    Goldilocks a(lhs);
    auto neg = a.neg().value();
    auto expected = NegMod(lhs);
    ASSERT_EQ(neg, expected);
  }
}

TEST(GoldilocksTest, SquareMatchesMod) {
  for (auto lhs : kInputs) {
    Goldilocks a(lhs);
    auto sq = a.square().value();
    auto expected = MulMod(lhs, lhs);
    ASSERT_EQ(sq, expected);
  }
}

TEST(GoldilocksTest, SubDoubleWraparound) {
  Goldilocks a((ORDER + 1) / 2);
  Goldilocks b(2);
  auto x = a * b;
  EXPECT_EQ(x.value(), Goldilocks::One().value());
  Goldilocks neg_one(ORDER - 1);
  EXPECT_EQ((Goldilocks::Zero() - x).value(), neg_one.value());
}

TEST(GoldilocksTest, AddDoubleWraparound) {
  Goldilocks a(std::numeric_limits<uint64_t>::max() - ORDER);
  Goldilocks b = Goldilocks::Two().neg();
  auto c = (a + a) + (b + b);
  auto d = (a + b) + (a + b);
  EXPECT_EQ(c.value(), d.value());
}
