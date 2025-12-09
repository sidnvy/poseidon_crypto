# Poseidon Crypto (C++17, header-only)

This is a header-only C++17 port of the Go code in this repository:
* Goldilocks field and quintic extension
* Poseidon2 hash over Goldilocks
* ECgFp5 curve arithmetic (fractional + Weierstrass)
* Schnorr signatures on ECgFp5

## Build & Test

Dependencies:
* CMake ≥ 3.14
* A C++17 toolchain
* OpenSSL (for RNG `RAND_bytes`)

Commands (from this directory):
```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

## Options

* `POSEIDON_PORTABLE_128=ON` – use portable `__uint128_t` Goldilocks math (default OFF, uses 64-bit epsilon reduction matching Go).

## Benchmarks

We ship a Google Benchmark binary `goldilocks_bench`:
```bash
cmake --build build
POSEIDON_BENCH_VECTOR=../hash/bench_vector ./build/goldilocks_bench --benchmark_filter=PoseidonHashVectors
```
If `POSEIDON_BENCH_VECTOR` is unset, it tries `../hash/bench_vector` and `../../hash/bench_vector` relative to the binary.

## Usage

Link the interface target `poseidon_crypto` and include headers under `include/poseidon/…`.
Example (CMake):
```cmake
add_executable(my_app main.cpp)
target_link_libraries(my_app PRIVATE poseidon_crypto)
target_include_directories(my_app PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
```

Key APIs:
* `poseidon::Goldilocks`, `poseidon::GoldilocksQuintic`
* `poseidon::poseidon2::HashNToHashNoPad`, `HashToQuinticExtension`
* `poseidon::ECgFp5Scalar`, `ECgFp5Point`, `WeierstrassPoint`
* `poseidon::SchnorrSignature`, `SchnorrPkFromSk`, `SchnorrSignHashedMessage`, `IsSchnorrSignatureValid`

## RNG

Nonce/key generation uses OpenSSL `RAND_bytes` for CSPRNG. For deterministic nonce schemes, add a derivation on the hashed message and secret key; the current implementation uses random nonces for simplicity.

## License

Apache 2.0 (matches the original Go codebase).

## Status

All Go tests have been ported to gtest and are passing. The project is header-only; linking is only needed for OpenSSL and test/benchmark binaries.

