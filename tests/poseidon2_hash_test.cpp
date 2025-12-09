#include "poseidon/poseidon2_hash.h"

#include <gtest/gtest.h>

#include <array>
#include <limits>
#include <vector>

using poseidon::Goldilocks;
using poseidon::poseidon2::HashNoPad;
using poseidon::poseidon2::HashNToHashNoPad;
using poseidon::poseidon2::HashNToMNoPad;
using poseidon::poseidon2::HashNToOne;
using poseidon::poseidon2::HashOut;
using poseidon::poseidon2::HashOutFromLittleEndianBytes;
using poseidon::poseidon2::HashOutFromUint64Array;
using poseidon::poseidon2::HashToQuinticExtension;
using poseidon::poseidon2::HashTwoToOne;
using poseidon::poseidon2::Permute;
using poseidon::poseidon2::Poseidon2Digest;
using poseidon::poseidon2::State;
using poseidon::poseidon2::WIDTH;

TEST(Poseidon2Test, PermuteMatchesVector) {
  State inp = {
      Goldilocks(5417613058500526590ULL), Goldilocks(2481548824842427254ULL),
      Goldilocks(6473243198879784792ULL), Goldilocks(1720313757066167274ULL),
      Goldilocks(2806320291675974571ULL), Goldilocks(7407976414706455446ULL),
      Goldilocks(1105257841424046885ULL), Goldilocks(7613435757403328049ULL),
      Goldilocks(3376066686066811538ULL), Goldilocks(5888575799323675710ULL),
      Goldilocks(6689309723188675948ULL), Goldilocks(2468250420241012720ULL),
  };

  Permute(inp);

  State expected = {
      Goldilocks(5364184781011389007ULL),  Goldilocks(15309475861242939136ULL),
      Goldilocks(5983386513087443499ULL),  Goldilocks(886942118604446276ULL),
      Goldilocks(14903657885227062600ULL), Goldilocks(7742650891575941298ULL),
      Goldilocks(1962182278500985790ULL),  Goldilocks(10213480816595178755ULL),
      Goldilocks(3510799061817443836ULL),  Goldilocks(4610029967627506430ULL),
      Goldilocks(7566382334276534836ULL),  Goldilocks(2288460879362380348ULL),
  };

  EXPECT_EQ(inp, expected);
}

TEST(Poseidon2Test, HashNToMNoPadMatchesVector) {
  std::array<Goldilocks, WIDTH> inp = {
      Goldilocks(2963773914414780088ULL), Goldilocks(8389525300242074234ULL),
      Goldilocks(3700959901615818008ULL), Goldilocks(6116199383751757212ULL),
      Goldilocks(3418607418699599889ULL), Goldilocks(8793277256263635044ULL),
      Goldilocks(448623437464918480ULL),  Goldilocks(1857310021116627925ULL),
      Goldilocks(6145634616307237342ULL), Goldilocks(1548353948794474539ULL),
      Goldilocks(2318110128254703527ULL), Goldilocks(8347759953730634762ULL),
  };

  auto res = HashNToMNoPad({inp.begin(), inp.end()}, 12);
  std::array<Goldilocks, WIDTH> expected = {
      Goldilocks(3627923032009111551ULL),  Goldilocks(1460752551327577353ULL),
      Goldilocks(1084214837491058067ULL),  Goldilocks(1841622875286057462ULL),
      Goldilocks(3996252440506437984ULL),  Goldilocks(1276718204392552803ULL),
      Goldilocks(8564515621134952155ULL),  Goldilocks(9252927025993202701ULL),
      Goldilocks(1147435538714642916ULL),  Goldilocks(16407277821156164797ULL),
      Goldilocks(11997661877740155273ULL), Goldilocks(12485021000320141292ULL),
  };

  ASSERT_EQ(res.size(), 12u);
  for (size_t i = 0; i < 12; ++i) {
    EXPECT_EQ(res[i], expected[i]) << "idx=" << i;
  }
}

TEST(Poseidon2Test, DigestMatchesManual) {
  Poseidon2Digest d;
  std::vector<uint8_t> in1 = {1, 2, 3, 4, 5, 6, 7, 0};
  std::vector<uint8_t> in2 = {7, 6, 5, 4, 3, 2, 1, 0};
  d.Write(in1);
  d.Write(in2);

  auto hash = d.Sum();
  auto g1 = Goldilocks::from_little_endian(in1.data(), in1.size());
  auto g2 = Goldilocks::from_little_endian(in2.data(), in2.size());
  auto hash2 = HashNoPad({g1, g2}).ToLittleEndianBytes();
  std::vector<uint8_t> hash2v(hash2.begin(), hash2.end());
  EXPECT_EQ(hash, hash2v);

  auto reconstructed = HashOutFromLittleEndianBytes(hash);
  auto h2 = HashNoPad({g1, g2});
  for (size_t i = 0; i < 4; ++i) {
    EXPECT_EQ(h2[i], reconstructed[i]);
  }
}

TEST(Poseidon2Test, HashNToHashNoPadMatchesVector) {
  auto res = HashNToHashNoPad({
      Goldilocks(11295517158488612626ULL),
      Goldilocks(10669470463693797151ULL),
      Goldilocks(17232114065640264171ULL),
      Goldilocks(4175927072186299193ULL),
      Goldilocks(13985285184240204531ULL),
      Goldilocks(7901017084268693144ULL),
      Goldilocks(4326299618263946178ULL),
      Goldilocks(14787024750292535041ULL),
      Goldilocks(894520636503353046ULL),
      Goldilocks(12556655399058578835ULL),
      Goldilocks(3097737892474696200ULL),
      Goldilocks(7515335668060050861ULL),
  });

  HashOut expected = HashOutFromUint64Array({15396602476382546759ULL, 12422280135166335470ULL,
                                             8165681190607828974ULL, 3475588160239961712ULL});
  for (size_t i = 0; i < 4; ++i) {
    EXPECT_EQ(res[i], expected[i]);
  }
}

TEST(Poseidon2Test, HashNToHashNoPadLarge) {
  auto res = HashNToHashNoPad({
      Goldilocks(Goldilocks::kMod + 1),
      Goldilocks(Goldilocks::kMod + 2),
      Goldilocks(Goldilocks::kMod + 3),
      Goldilocks(std::numeric_limits<uint64_t>::max()),
      Goldilocks(std::numeric_limits<uint64_t>::max() - 1),
  });

  HashOut expected = HashOutFromUint64Array({14216040864787980138ULL, 17275303675000904868ULL,
                                             11831395338463193314ULL, 281267649235863375ULL});

  for (size_t i = 0; i < 4; ++i) {
    EXPECT_EQ(res[i], expected[i]);
  }
}

TEST(Poseidon2Test, HashTwoToOne) {
  HashOut input1 = HashOutFromUint64Array({3777312593917610528ULL, 6858608920877200812ULL,
                                           5269611035257552853ULL, 10607733449481270434ULL});
  HashOut input2 = HashOutFromUint64Array({10355703322562521155ULL, 1039917189921776884ULL,
                                           10844249567941924238ULL, 14291130953945924124ULL});

  HashOut expected = HashOutFromUint64Array({1453933811752520343ULL, 16186418140372484281ULL,
                                             9207215809524681813ULL, 10182182911172027974ULL});

  auto res = HashTwoToOne(input1, input2);
  for (size_t i = 0; i < 4; ++i) {
    EXPECT_EQ(res[i], expected[i]);
  }
}

TEST(Poseidon2Test, HashNToOneChain) {
  std::vector<HashOut> hashIns;
  hashIns.push_back(HashNToHashNoPad({
      Goldilocks(18231458557829081414ULL),
      Goldilocks(16449039301999856654ULL),
      Goldilocks(14758090268883299362ULL),
      Goldilocks(10271725147130672875ULL),
      Goldilocks(6253304685402495037ULL),
      Goldilocks(16079709420464120062ULL),
      Goldilocks(10838593640248082543ULL),
      Goldilocks(2974225335734585509ULL),
      Goldilocks(6365466669981419503ULL),
      Goldilocks(12964544245312854826ULL),
      Goldilocks(3161534615047618958ULL),
      Goldilocks(15109271288782125222ULL),
  }));
  for (int i = 1; i < 12; ++i) {
    hashIns.push_back(HashTwoToOne(hashIns.back(), hashIns.back()));
  }

  auto res = HashNToOne(hashIns);
  HashOut expected = HashOutFromUint64Array({3346041518891302234ULL, 10181430332820953144ULL,
                                             14852547783810217847ULL, 17043509806476508794ULL});

  for (size_t i = 0; i < 4; ++i) {
    EXPECT_EQ(res[i], expected[i]);
  }
}

TEST(Poseidon2Test, HashToQuinticExtension) {
  auto result = HashToQuinticExtension({
      Goldilocks(3451004116618606032ULL),
      Goldilocks(11263134342958518251ULL),
      Goldilocks(10957204882857370932ULL),
      Goldilocks(5369763041201481933ULL),
      Goldilocks(7695734348563036858ULL),
      Goldilocks(1393419330378128434ULL),
      Goldilocks(7387917082382606332ULL),
  });

  std::array<uint64_t, 5> expected = {17992684813643984528ULL, 5243896189906434327ULL,
                                      7705560276311184368ULL, 2785244775876017560ULL,
                                      14449776097783372302ULL};
  auto limbs = result.limbs();
  for (size_t i = 0; i < 5; ++i) {
    EXPECT_EQ(limbs[i], Goldilocks(expected[i])) << "idx=" << i;
  }
}
