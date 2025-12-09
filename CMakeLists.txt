cmake_minimum_required(VERSION 3.14)

project(poseidon_crypto_cpp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(POSEIDON_PORTABLE_128 "Use portable __uint128_t Goldilocks math" OFF)

# Build knobs (default ON when this is the top-level project)
set(POSEIDON_IS_TOPLEVEL OFF)
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  set(POSEIDON_IS_TOPLEVEL ON)
endif()
option(POSEIDON_BUILD_TESTS "Build poseidon crypto tests" ${POSEIDON_IS_TOPLEVEL})
option(POSEIDON_BUILD_BENCHMARKS "Build poseidon crypto benchmarks" ${POSEIDON_IS_TOPLEVEL})

include(FetchContent)

# Header-only interface library
add_library(poseidon_crypto INTERFACE)
target_include_directories(poseidon_crypto
  INTERFACE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_compile_features(poseidon_crypto INTERFACE cxx_std_17)
if(POSEIDON_PORTABLE_128)
  target_compile_definitions(poseidon_crypto INTERFACE POSEIDON_GOLDILOCKS_PORTABLE_128=1)
endif()

find_package(OpenSSL REQUIRED)
target_link_libraries(poseidon_crypto INTERFACE OpenSSL::Crypto)

if(POSEIDON_BUILD_TESTS)
  # GoogleTest for unit tests
  FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.14.0.zip
  )
  set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
  set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(googletest)

  enable_testing()

  add_executable(poseidon_crypto_tests
    tests/goldilocks_test.cpp
    tests/goldilocks_quintic_extension_test.cpp
    tests/poseidon2_hash_test.cpp
    tests/ecgfp5_scalar_test.cpp
    tests/ecgfp5_point_test.cpp
    tests/ecgfp5_weierstrass_test.cpp
    tests/schnorr_test.cpp
  )

  target_link_libraries(poseidon_crypto_tests
    PRIVATE
      poseidon_crypto
      GTest::gtest_main
  )

  include(GoogleTest)
  gtest_discover_tests(poseidon_crypto_tests)
endif()

if(POSEIDON_BUILD_BENCHMARKS)
  # Google Benchmark for microbenchmarks
  FetchContent_Declare(
    benchmark
    URL https://github.com/google/benchmark/archive/refs/tags/v1.8.3.zip
  )
  set(BENCHMARK_ENABLE_TESTING OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(benchmark)

  add_executable(goldilocks_bench
    bench/goldilocks_bench.cpp
  )
  target_link_libraries(goldilocks_bench PRIVATE poseidon_crypto)
  target_link_libraries(goldilocks_bench PRIVATE benchmark::benchmark benchmark::benchmark_main)
endif()

