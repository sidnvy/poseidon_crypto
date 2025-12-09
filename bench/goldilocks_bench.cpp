#include <benchmark/benchmark.h>
#include <fstream>
#include <random>
#include <sstream>
#include <vector>

#include "poseidon/goldilocks.h"
#include "poseidon/poseidon2_hash.h"

using poseidon::Goldilocks;
using poseidon::poseidon2::Permute;
using poseidon::poseidon2::State;

static std::vector<Goldilocks> MakeRandomVec(size_t n) {
  std::mt19937_64 rng(42);
  std::uniform_int_distribution<uint64_t> dist(0, Goldilocks::kMod - 1);
  std::vector<Goldilocks> v(n);
  for (auto& x : v) x = Goldilocks(dist(rng));
  return v;
}

static void BM_Add(benchmark::State& state) {
  auto a = MakeRandomVec(1 << 20);
  auto b = MakeRandomVec(1 << 20);
  for (auto _ : state) {
    Goldilocks acc = Goldilocks::Zero();
    for (size_t i = 0; i < a.size(); ++i) {
      acc = acc + a[i] + b[i];
    }
    benchmark::DoNotOptimize(acc);
  }
  state.SetItemsProcessed(state.iterations() * a.size());
}
BENCHMARK(BM_Add);

static void BM_Mul(benchmark::State& state) {
  auto a = MakeRandomVec(1 << 20);
  for (auto _ : state) {
    Goldilocks acc = Goldilocks::One();
    for (auto& x : a) acc = acc * x;
    benchmark::DoNotOptimize(acc);
  }
  state.SetItemsProcessed(state.iterations() * a.size());
}
BENCHMARK(BM_Mul);

static void BM_PoseidonPermute(benchmark::State& state) {
  std::mt19937_64 rng(43);
  std::uniform_int_distribution<uint64_t> dist(0, Goldilocks::kMod - 1);
  State s{};
  for (auto _ : state) {
    for (auto& v : s) v = Goldilocks(dist(rng));
    Permute(s);
    benchmark::DoNotOptimize(s);
  }
  state.SetItemsProcessed(state.iterations());
}
BENCHMARK(BM_PoseidonPermute);

static std::vector<std::vector<Goldilocks>> LoadBenchVectors() {
  const char* env = std::getenv("POSEIDON_BENCH_VECTOR");
  std::vector<std::string> candidates;
  if (env) candidates.emplace_back(env);
  // default relative to repo root (binary usually in cpp/build)
  candidates.emplace_back("../hash/bench_vector");
  candidates.emplace_back("../../hash/bench_vector");

  for (const auto& path : candidates) {
    std::ifstream file(path);
    if (!file.is_open()) continue;
    std::vector<std::vector<Goldilocks>> inputs;
    std::string line;
    while (std::getline(file, line)) {
      std::stringstream ss(line);
      std::string item;
      std::vector<Goldilocks> row;
      while (std::getline(ss, item, ',')) {
        uint64_t v = 0;
        try {
          v = std::stoull(item);
        } catch (...) {
          row.clear();
          break;
        }
        row.emplace_back(v);
      }
      if (!row.empty()) inputs.emplace_back(std::move(row));
    }
    if (!inputs.empty()) return inputs;
  }
  return {};
}

static void BM_PoseidonHashVectors(benchmark::State& state) {
  static const auto inputs = LoadBenchVectors();
  if (inputs.empty()) {
    state.SkipWithError("bench_vector not found (set POSEIDON_BENCH_VECTOR)");
    return;
  }
  for (auto _ : state) {
    for (const auto& in : inputs) {
      auto out = poseidon::poseidon2::HashNToHashNoPad(in);
      benchmark::DoNotOptimize(out);
    }
  }
  state.SetItemsProcessed(state.iterations() * inputs.size());
}
BENCHMARK(BM_PoseidonHashVectors);

BENCHMARK_MAIN();

