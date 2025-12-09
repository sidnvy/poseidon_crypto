// Poseidon2 hash over Goldilocks field.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "poseidon/goldilocks.h"
#include "poseidon/goldilocks_quintic_extension.h"

namespace poseidon {
namespace poseidon2 {

constexpr size_t WIDTH = 12;
constexpr size_t RATE = 8;
constexpr size_t OUT = 4;
constexpr size_t D = 7;
constexpr size_t ROUNDS_F = 8;
constexpr size_t ROUNDS_F_HALF = 4;
constexpr size_t ROUNDS_P = 22;

using State = std::array<Goldilocks, WIDTH>;

struct HashOut {
  std::array<Goldilocks, OUT> limbs{};

  std::array<uint8_t, Goldilocks::kBytes * OUT> ToLittleEndianBytes() const {
    std::array<uint8_t, Goldilocks::kBytes * OUT> out{};
    for (size_t i = 0; i < OUT; ++i) {
      auto b = limbs[i].to_little_endian();
      for (size_t j = 0; j < Goldilocks::kBytes; ++j) {
        out[i * Goldilocks::kBytes + j] = b[j];
      }
    }
    return out;
  }

  Goldilocks& operator[](size_t idx) { return limbs[idx]; }
  const Goldilocks& operator[](size_t idx) const { return limbs[idx]; }
};

inline HashOut HashOutFromUint64Array(const std::array<uint64_t, OUT>& arr) {
  HashOut h;
  for (size_t i = 0; i < OUT; ++i) h.limbs[i] = Goldilocks(arr[i]);
  return h;
}

inline HashOut EmptyHashOut() { return {}; }

inline HashOut HashOutFromLittleEndianBytes(const std::array<uint8_t, Goldilocks::kBytes * OUT>& b) {
  HashOut h;
  for (size_t i = 0; i < OUT; ++i) {
    h.limbs[i] = Goldilocks::from_little_endian(&b[i * Goldilocks::kBytes], Goldilocks::kBytes);
  }
  return h;
}

inline HashOut HashOutFromLittleEndianBytes(const std::vector<uint8_t>& b) {
  if (b.size() != Goldilocks::kBytes * OUT) {
    throw std::runtime_error("HashOut bytes length must be 32");
  }
  std::array<uint8_t, Goldilocks::kBytes * OUT> arr{};
  std::copy(b.begin(), b.end(), arr.begin());
  return HashOutFromLittleEndianBytes(arr);
}

// ---- Constants ----
inline const std::array<std::array<Goldilocks, WIDTH>, ROUNDS_F> EXTERNAL_CONSTANTS = {{
    {Goldilocks(15492826721047263190ULL), Goldilocks(11728330187201910315ULL),
     Goldilocks(8836021247773420868ULL), Goldilocks(16777404051263952451ULL),
     Goldilocks(5510875212538051896ULL), Goldilocks(6173089941271892285ULL),
     Goldilocks(2927757366422211339ULL), Goldilocks(10340958981325008808ULL),
     Goldilocks(8541987352684552425ULL), Goldilocks(9739599543776434497ULL),
     Goldilocks(15073950188101532019ULL), Goldilocks(12084856431752384512ULL)},
    {Goldilocks(4584713381960671270ULL), Goldilocks(8807052963476652830ULL),
     Goldilocks(54136601502601741ULL), Goldilocks(4872702333905478703ULL),
     Goldilocks(5551030319979516287ULL), Goldilocks(12889366755535460989ULL),
     Goldilocks(16329242193178844328ULL), Goldilocks(412018088475211848ULL),
     Goldilocks(10505784623379650541ULL), Goldilocks(9758812378619434837ULL),
     Goldilocks(7421979329386275117ULL), Goldilocks(375240370024755551ULL)},
    {Goldilocks(3331431125640721931ULL), Goldilocks(15684937309956309981ULL),
     Goldilocks(578521833432107983ULL), Goldilocks(14379242000670861838ULL),
     Goldilocks(17922409828154900976ULL), Goldilocks(8153494278429192257ULL),
     Goldilocks(15904673920630731971ULL), Goldilocks(11217863998460634216ULL),
     Goldilocks(3301540195510742136ULL), Goldilocks(9937973023749922003ULL),
     Goldilocks(3059102938155026419ULL), Goldilocks(1895288289490976132ULL)},
    {Goldilocks(5580912693628927540ULL), Goldilocks(10064804080494788323ULL),
     Goldilocks(9582481583369602410ULL), Goldilocks(10186259561546797986ULL),
     Goldilocks(247426333829703916ULL), Goldilocks(13193193905461376067ULL),
     Goldilocks(6386232593701758044ULL), Goldilocks(17954717245501896472ULL),
     Goldilocks(1531720443376282699ULL), Goldilocks(2455761864255501970ULL),
     Goldilocks(11234429217864304495ULL), Goldilocks(4746959618548874102ULL)},
    {Goldilocks(13571697342473846203ULL), Goldilocks(17477857865056504753ULL),
     Goldilocks(15963032953523553760ULL), Goldilocks(16033593225279635898ULL),
     Goldilocks(14252634232868282405ULL), Goldilocks(8219748254835277737ULL),
     Goldilocks(7459165569491914711ULL), Goldilocks(15855939513193752003ULL),
     Goldilocks(16788866461340278896ULL), Goldilocks(7102224659693946577ULL),
     Goldilocks(3024718005636976471ULL), Goldilocks(13695468978618890430ULL)},
    {Goldilocks(8214202050877825436ULL), Goldilocks(2670727992739346204ULL),
     Goldilocks(16259532062589659211ULL), Goldilocks(11869922396257088411ULL),
     Goldilocks(3179482916972760137ULL), Goldilocks(13525476046633427808ULL),
     Goldilocks(3217337278042947412ULL), Goldilocks(14494689598654046340ULL),
     Goldilocks(15837379330312175383ULL), Goldilocks(8029037639801151344ULL),
     Goldilocks(2153456285263517937ULL), Goldilocks(8301106462311849241ULL)},
    {Goldilocks(13294194396455217955ULL), Goldilocks(17394768489610594315ULL),
     Goldilocks(12847609130464867455ULL), Goldilocks(14015739446356528640ULL),
     Goldilocks(5879251655839607853ULL), Goldilocks(9747000124977436185ULL),
     Goldilocks(8950393546890284269ULL), Goldilocks(10765765936405694368ULL),
     Goldilocks(14695323910334139959ULL), Goldilocks(16366254691123000864ULL),
     Goldilocks(15292774414889043182ULL), Goldilocks(10910394433429313384ULL)},
    {Goldilocks(17253424460214596184ULL), Goldilocks(3442854447664030446ULL),
     Goldilocks(3005570425335613727ULL), Goldilocks(10859158614900201063ULL),
     Goldilocks(9763230642109343539ULL), Goldilocks(6647722546511515039ULL),
     Goldilocks(909012944955815706ULL), Goldilocks(18101204076790399111ULL),
     Goldilocks(11588128829349125809ULL), Goldilocks(15863878496612806566ULL),
     Goldilocks(5201119062417750399ULL), Goldilocks(176665553780565743ULL)},
}};

inline const std::array<Goldilocks, ROUNDS_P> INTERNAL_CONSTANTS = {
    Goldilocks(11921381764981422944ULL), Goldilocks(10318423381711320787ULL),
    Goldilocks(8291411502347000766ULL),  Goldilocks(229948027109387563ULL),
    Goldilocks(9152521390190983261ULL),  Goldilocks(7129306032690285515ULL),
    Goldilocks(15395989607365232011ULL), Goldilocks(8641397269074305925ULL),
    Goldilocks(17256848792241043600ULL), Goldilocks(6046475228902245682ULL),
    Goldilocks(12041608676381094092ULL), Goldilocks(12785542378683951657ULL),
    Goldilocks(14546032085337914034ULL), Goldilocks(3304199118235116851ULL),
    Goldilocks(16499627707072547655ULL), Goldilocks(10386478025625759321ULL),
    Goldilocks(13475579315436919170ULL), Goldilocks(16042710511297532028ULL),
    Goldilocks(1411266850385657080ULL),  Goldilocks(9024840976168649958ULL),
    Goldilocks(14047056970978379368ULL), Goldilocks(838728605080212101ULL)};

inline const std::array<uint64_t, WIDTH> MATRIX_DIAG_12_U64 = {
    0xc3b6c08e23ba9300ULL, 0xd84b5de94a324fb6ULL, 0x0d0c371c5b35b84fULL,
    0x7964f570e7188037ULL, 0x5daf18bbd996604bULL, 0x6743bc47b9595257ULL,
    0x5528b9362c59bb70ULL, 0xac45e25b7127b68bULL, 0xa2077d7dfbb606b5ULL,
    0xf3faac6faee378aeULL, 0x0c6388b51545e883ULL, 0xd27dbb6944917b60ULL};

inline void sboxP(size_t index, State& state);
inline void sbox(State& state);
inline void internalLinearLayer(State& state);
inline void externalLinearLayer(State& state);
inline void addRC(State& state, size_t round);
inline void addRCI(State& state, size_t round);
inline void fullRounds(State& state, size_t start);
inline void partialRounds(State& state);
inline void Permute(State& state);

inline std::vector<Goldilocks> HashNToMNoPad(const std::vector<Goldilocks>& input,
                                             size_t num_outputs) {
  State perm{};
  for (size_t i = 0; i < input.size(); i += RATE) {
    for (size_t j = 0; j < RATE && i + j < input.size(); ++j) {
      perm[j] = input[i + j];
    }
    Permute(perm);
  }

  std::vector<Goldilocks> outputs;
  outputs.reserve(num_outputs);
  while (outputs.size() < num_outputs) {
    for (size_t i = 0; i < RATE; ++i) {
      outputs.push_back(perm[i]);
      if (outputs.size() == num_outputs) return outputs;
    }
    Permute(perm);
  }
  return outputs;
}

inline HashOut HashNToHashNoPad(const std::vector<Goldilocks>& input) {
  auto res = HashNToMNoPad(input, OUT);
  HashOut h;
  for (size_t i = 0; i < OUT; ++i) h.limbs[i] = res[i];
  return h;
}

inline HashOut HashNoPad(const std::vector<Goldilocks>& input) {
  return HashNToHashNoPad(input);
}

inline GoldilocksQuintic HashToQuinticExtension(const std::vector<Goldilocks>& input) {
  auto res = HashNToMNoPad(input, 5);
  std::array<uint64_t, 5> limbs{};
  for (size_t i = 0; i < 5; ++i) limbs[i] = res[i].value();
  return GoldilocksQuintic::FromUint64Array(limbs);
}

inline HashOut HashTwoToOne(const HashOut& a, const HashOut& b) {
  std::vector<Goldilocks> input;
  input.reserve(2 * OUT);
  for (auto v : a.limbs) input.push_back(v);
  for (auto v : b.limbs) input.push_back(v);
  return HashNToHashNoPad(input);
}

inline HashOut HashNToOne(const std::vector<HashOut>& inputs) {
  if (inputs.empty()) return EmptyHashOut();
  if (inputs.size() == 1) return inputs[0];
  HashOut res = HashTwoToOne(inputs[0], inputs[1]);
  for (size_t i = 2; i < inputs.size(); ++i) {
    res = HashTwoToOne(res, inputs[i]);
  }
  return res;
}

// ---- Permutation internals ----

inline void externalLinearLayer(State& s) {
  for (size_t i = 0; i < 3; ++i) {  // 4-size windows
    Goldilocks t0 = s[4 * i] + s[4 * i + 1];
    Goldilocks t1 = s[4 * i + 2] + s[4 * i + 3];
    Goldilocks t2 = t0 + t1;
    Goldilocks t3 = t2 + s[4 * i + 1];
    Goldilocks t4 = t2 + s[4 * i + 3];
    Goldilocks t5 = s[4 * i] + s[4 * i];
    Goldilocks t6 = s[4 * i + 2] + s[4 * i + 2];
    s[4 * i] = t3 + t0;
    s[4 * i + 1] = t6 + t3;
    s[4 * i + 2] = t1 + t4;
    s[4 * i + 3] = t5 + t4;
  }

  std::array<Goldilocks, 4> sums{};
  for (size_t k = 0; k < 4; ++k) {
    for (size_t j = 0; j < WIDTH; j += 4) sums[k] = sums[k] + s[j + k];
  }
  for (size_t i = 0; i < WIDTH; ++i) {
    s[i] = s[i] + sums[i % 4];
  }
}

inline void internalLinearLayer(State& state) {
  Goldilocks sum = state[0];
  for (size_t i = 1; i < WIDTH; ++i) sum = sum + state[i];
  for (size_t i = 0; i < WIDTH; ++i) {
    state[i] = state[i] * Goldilocks(MATRIX_DIAG_12_U64[i]) + sum;
  }
}

inline void sboxP(size_t index, State& state) {
  Goldilocks x = state[index];
  Goldilocks x2 = x.square();
  Goldilocks x3 = x2 * x;
  Goldilocks x6 = x3.square();
  state[index] = x6 * x;
}

inline void sbox(State& state) {
  for (size_t i = 0; i < WIDTH; ++i) sboxP(i, state);
}

inline void addRC(State& state, size_t round) {
  for (size_t i = 0; i < WIDTH; ++i) state[i] = state[i] + EXTERNAL_CONSTANTS[round][i];
}

inline void addRCI(State& state, size_t round) {
  state[0] = state[0] + INTERNAL_CONSTANTS[round];
}

inline void fullRounds(State& state, size_t start) {
  for (size_t r = start; r < start + ROUNDS_F_HALF; ++r) {
    addRC(state, r);
    sbox(state);
    externalLinearLayer(state);
  }
}

inline void partialRounds(State& state) {
  for (size_t r = 0; r < ROUNDS_P; ++r) {
    addRCI(state, r);
    sboxP(0, state);
    internalLinearLayer(state);
  }
}

inline void Permute(State& state) {
  externalLinearLayer(state);
  fullRounds(state, 0);
  partialRounds(state);
  fullRounds(state, ROUNDS_F_HALF);
}

// ---- Digest helper (streaming) ----
class Poseidon2Digest {
 public:
  Poseidon2Digest() { Reset(); }

  void Reset() { data_.clear(); }

  void Write(const std::vector<uint8_t>& bytes) {
    if (bytes.size() % Goldilocks::kBytes != 0) {
      throw std::runtime_error("input bytes len should be multiple of 8");
    }
    auto elems = ArrayFromCanonicalLittleEndianBytes(bytes);
    data_.insert(data_.end(), elems.begin(), elems.end());
  }

  std::vector<uint8_t> Sum() {
    HashOut h = HashNToHashNoPad(data_);
    auto b = h.ToLittleEndianBytes();
    std::vector<uint8_t> out(b.begin(), b.end());
    data_.clear();
    return out;
  }

 private:
  std::vector<Goldilocks> data_;
};

}  // namespace poseidon2
}  // namespace poseidon

