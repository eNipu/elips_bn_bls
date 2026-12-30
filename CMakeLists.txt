# ELiPS -- pairing-based cryptography over BN and BLS12 curves.
#
# Replaces the autotools build (issue #2).
#
#   cmake -B build -DCMAKE_BUILD_TYPE=Release
#   cmake --build build -j
#   ctest --test-dir build --output-on-failure
#
# Sanitizer builds:
#   cmake -B build-asan -DCMAKE_BUILD_TYPE=Asan
#
# Curve selection: the Phase 3 arithmetic in src/arith is compiled per curve,
# because FP_LIMBS has to be a compile-time constant for the loops to unroll and
# for the Phase 6 assembly to target a known width (plan section 1.5). The
# legacy mpz layer in src/*.c still picks its curve at runtime, so the two
# coexist until the migration finishes.

cmake_minimum_required(VERSION 3.16)
project(elips
  VERSION 1.0.1
  DESCRIPTION "Efficient Library for Pairing-based Systems (BN, BLS12)"
  LANGUAGES C ASM)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

option(ELIPS_BUILD_TESTS "Build the test suite" ON)
option(ELIPS_WERROR      "Treat warnings as errors" OFF)

# ------------------------------------------------------------ curve selection
# The modern arithmetic needs its curve at compile time: FP_LIMBS has to be a
# constant for the loops to unroll and for the Phase 6 assembly to target a
# known width. So a consumer picks one curve and gets one library.
#
#   cmake -B build -DELIPS_CURVE=BLS12_381
#
# That is the target that gets installed and that find_package(ELiPS) hands
# back as ELiPS::arith. The test suite still builds all three, because the
# vectors have to cover all three.
set(ELIPS_CURVES BLS12_381 BLS12_461 BN_462 KSS16)
set(ELIPS_CURVE "BLS12_381" CACHE STRING
    "Curve for the installed library: BLS12_381 (the standard one), BLS12_461, BN_462 or KSS16")
set_property(CACHE ELIPS_CURVE PROPERTY STRINGS ${ELIPS_CURVES})
if(NOT ELIPS_CURVE IN_LIST ELIPS_CURVES)
  message(FATAL_ERROR
    "ELIPS_CURVE is '${ELIPS_CURVE}'. Choose one of: ${ELIPS_CURVES}")
endif()

# ---------------------------------------------------------------- sanitizers
# Exposed as build types so a sanitizer run is one cache variable, not a
# hand-assembled flag string.
set(_san_common "-O1 -g -fno-omit-frame-pointer")
set(CMAKE_C_FLAGS_ASAN  "${_san_common} -fsanitize=address,undefined -fno-sanitize-recover=all"
    CACHE STRING "" FORCE)
set(CMAKE_C_FLAGS_UBSAN "${_san_common} -fsanitize=undefined -fno-sanitize-recover=all"
    CACHE STRING "" FORCE)
set(CMAKE_C_FLAGS_MSAN  "${_san_common} -fsanitize=memory -fsanitize-memory-track-origins"
    CACHE STRING "" FORCE)
foreach(_t ASAN UBSAN MSAN)
  set(CMAKE_EXE_LINKER_FLAGS_${_t}    "${CMAKE_C_FLAGS_${_t}}" CACHE STRING "" FORCE)
  set(CMAKE_SHARED_LINKER_FLAGS_${_t} "${CMAKE_C_FLAGS_${_t}}" CACHE STRING "" FORCE)
endforeach()
mark_as_advanced(CMAKE_C_FLAGS_ASAN CMAKE_C_FLAGS_UBSAN CMAKE_C_FLAGS_MSAN)

# GMP is a TEST dependency, not a library one.
#
# The shipped library has no runtime dependencies at all: nothing under src/
# includes gmp.h. GMP stays because the test suite uses it as an INDEPENDENT
# ORACLE -- fp_difftest compares the whole Montgomery layer against mpz,
# wide_test compares the wide reduction against mpn_sec_div_r, and edge_test
# checks both inversions against mpz_invert. Agreement with a separate
# implementation is evidence; agreement with ourselves is not.
#
# That is also why it is only REQUIRED when the tests are being built. A
# consumer of the installed library needs no GMP, which is what makes a
# WebAssembly build, a Python wheel and an npm package possible.
if(ELIPS_BUILD_TESTS)
  find_package(GMP REQUIRED)
else()
  find_package(GMP QUIET)
endif()

# ------------------------------------------------------------------- library
# One library, built once per curve (issue #17 retired the second one).
#
# There used to be a runtime-curve mpz_t layer under src/*.c alongside this,
# carrying the public headers, defects A3 and A4, and the wrong-exponent final
# exponentiation of issue #16. It is gone; these are the only sources now.
set(ELIPS_ARITH_SOURCES
  src/arith/fp.c
  src/arith/fpx.c
  src/arith/ec.c
  src/arith/serialize.c
  src/arith/wide.c
  src/pairing/miller.c
  src/hash/sha256.c
  src/hash/hash_to_curve.c
  src/util/random.c
  src/util/sysrand.c)

# Assembly. The .S files are guarded internally by #if on the target
# architecture, so listing one on a machine it does not target compiles to an
# empty object rather than a build failure, and CMake needs no host test. The
# C in src/arith/fp.c decides at runtime whether to call in, and the portable
# implementation is compiled and tested either way.
#
# Whether this earns its place was measured before it was written. See the
# backend-selection comment in src/arith/fp.c, and issue #7.
#
# The fp_mul/fp_addsub/fp_lazy files are width-generic (6- and 8-limb field
# variants), so KSS16 -- also a 6-limb, sparse-modulus field -- gets them too.
# The fp2/fp6/fp12 comb files are BLS/BN pairing arithmetic over the Fp12
# tower that KSS16 does not have.
set(ELIPS_ASM_FP_SOURCES
  src/arith/fp_mul_x86_64.S
  src/arith/fp_addsub_x86_64.S
  src/arith/fp_lazy_x86_64.S
  src/arith/fp_mul_aarch64.S
  src/arith/fp_addsub_aarch64.S
  src/arith/fp_lazy_aarch64.S)
set(ELIPS_ASM_PAIRING_SOURCES
  src/arith/fp2_mulx2_x86_64.S
  src/arith/fp6_comb_x2_x86_64.S
  src/arith/fp12_line_comb_x2_x86_64.S
  src/arith/fp2_mulx2_aarch64.S
  src/arith/fp6_comb_x2_aarch64.S
  src/arith/fp12_line_comb_x2_aarch64.S)
list(APPEND ELIPS_ARITH_SOURCES
  ${ELIPS_ASM_FP_SOURCES} ${ELIPS_ASM_PAIRING_SOURCES})

# KSS16 has no Fp2 twist / GLV / hash-to-curve layer: its G2 lives directly in
# E(Fp16), so the library for that curve swaps fpx/miller/hash out for the
# Fp16 tower and the KSS16 pairing.
set(ELIPS_ARITH_SOURCES_KSS16
  src/arith/fp.c
  src/arith/fp16.c
  src/arith/fp16_sqrt.c
  src/arith/wide.c
  src/arith/ec.c
  src/pairing/kss16_pairing.c
  src/util/random.c
  src/util/sysrand.c
  ${ELIPS_ASM_FP_SOURCES})

foreach(_cv IN LISTS ELIPS_CURVES)
  if(_cv STREQUAL "KSS16")
    set(_srcs ${ELIPS_ARITH_SOURCES_KSS16})
  else()
    set(_srcs ${ELIPS_ARITH_SOURCES})
  endif()
  add_library(elips_arith_${_cv} STATIC ${_srcs})
  target_include_directories(elips_arith_${_cv} PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<INSTALL_INTERFACE:include>)
  target_compile_definitions(elips_arith_${_cv} PUBLIC ELIPS_CURVE_${_cv})
  target_compile_options(elips_arith_${_cv} PRIVATE -Wall -Wextra)
  if(ELIPS_WERROR)
    target_compile_options(elips_arith_${_cv} PRIVATE -Werror)
  endif()
  set_target_properties(elips_arith_${_cv} PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    VERSION   ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR})
endforeach()

# ------------------------------------------------------------- BLS layer
# A separate target, deliberately.
#
# The development plan (sections 8 and 10.8) keeps protocol code out of the
# core library, on the reasoning that signing, aggregation and a ciphersuite
# registry are not curve concerns. That reasoning stands. The plan also
# says such a layer "can be built on top without touching this library", and
# this is that: elips_bls links elips_arith and includes only its PUBLIC
# headers. Deleting this target would leave the core exactly as it is.
#
# BLS12-381 only. The other two curves have no registered ciphersuite, so an
# "IETF BLS signature on BN-462" would interoperate with nothing and would be a
# claim the layer cannot make. See issue #25.
add_library(elips_bls STATIC src/bls/bls.c src/bls/hkdf.c)
target_link_libraries(elips_bls PUBLIC elips_arith_BLS12_381)
target_include_directories(elips_bls PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/bls)
target_compile_options(elips_bls PRIVATE -Wall -Wextra)
if(ELIPS_WERROR)
  target_compile_options(elips_bls PRIVATE -Werror)
endif()
set_target_properties(elips_bls PROPERTIES POSITION_INDEPENDENT_CODE ON)
add_library(ELiPS::bls ALIAS elips_bls)

# The selected curve, under a stable name. This is what gets installed, so a
# downstream project writes target_link_libraries(app PRIVATE ELiPS::arith)
# and never names a curve in its own build files.
add_library(ELiPS::arith ALIAS elips_arith_${ELIPS_CURVE})
message(STATUS "ELiPS curve for the installed library: ${ELIPS_CURVE}")

# --------------------------------------------------------------------- tests
if(ELIPS_BUILD_TESTS)
  enable_testing()

  # Every test target gets the same warning treatment as the library. Without
  # this, "zero warnings" would describe half the code.
  function(elips_test_warnings tgt)
    target_compile_options(${tgt} PRIVATE -Wall -Wextra)
    if(ELIPS_WERROR)
      target_compile_options(${tgt} PRIVATE -Werror)
    endif()
  endfunction()

  # Curve-name to vector-file mapping, used by several suites below.
  set(_vec_BLS12_381 bls12_381)
  set(_vec_BLS12_461 bls12_461)
  set(_vec_BN_462    bn_462)
  set(_vec_KSS16     kss16)

  # Differential test: the new Montgomery layer against GMP's mpz, on random
  # inputs plus the boundary values that Montgomery code actually gets wrong.
  foreach(_cv IN LISTS ELIPS_CURVES)
    add_executable(fp_difftest_${_cv} test/fp_difftest.c)
    target_link_libraries(fp_difftest_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    elips_test_warnings(fp_difftest_${_cv})
    add_test(NAME fp.diff.${_cv} COMMAND fp_difftest_${_cv} 20000)
    set_tests_properties(fp.diff.${_cv} PROPERTIES TIMEOUT 900)
  endforeach()

  # KSS16 pairing: KAT plus bilinearity, subgroup and ate/Tate agreement.
  # KSS16 has no Fp2 twist layer, so only the pairing test runs for it.
  if(KSS16 IN_LIST ELIPS_CURVES)
    add_executable(kss16_pairing_test test/kss16_pairing_test.c)
    target_link_libraries(kss16_pairing_test PRIVATE elips_arith_KSS16 GMP::GMP)
    target_include_directories(kss16_pairing_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    elips_test_warnings(kss16_pairing_test)
    add_test(NAME pairing.KSS16
             COMMAND kss16_pairing_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(pairing.KSS16 PROPERTIES TIMEOUT 900)
  endif()

  # The wide reduction that replaced GMP's mpn_sec_div_r, against GMP. This is
  # the test that makes GMP's remaining presence worth its place: a
  # constant-time reduction checked only against itself is not checked.
  foreach(_cv IN LISTS ELIPS_CURVES)
    if(_cv STREQUAL "KSS16")
      continue()  # wide.c is the BLS/BN Montgomery path; KSS16 reuses fp.c's
    endif()
    add_executable(wide_test_${_cv} test/wide_test.c)
    target_link_libraries(wide_test_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    elips_test_warnings(wide_test_${_cv})
    add_test(NAME wide.${_cv} COMMAND wide_test_${_cv} 4000)
    set_tests_properties(wide.${_cv} PROPERTIES TIMEOUT 900)
  endforeach()

  # The BLS layer without Python. crosscheck_bls_pyecc.py is the stronger
  # test, and it needs py_ecc installed; a suite that cannot run without a pip
  # package is a suite that stops being run.
  add_executable(bls_test test/bls_test.c)
  target_link_libraries(bls_test PRIVATE elips_bls)
  target_include_directories(bls_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/bls)
  elips_test_warnings(bls_test)
  add_test(NAME bls.vectors COMMAND bls_test)
  set_tests_properties(bls.vectors PROPERTIES TIMEOUT 900)

  # The Phase 0 field and curve vectors, from the independent Python oracle.
  # Vector file and compiled curve must match; the runner enforces it.
  # KSS16 has no kat_runner vector file (its suite is pairing.KSS16 above).
  foreach(_cv IN LISTS ELIPS_CURVES)
    if(_cv STREQUAL "KSS16")
      continue()
    endif()
    add_executable(kat_runner_${_cv} test/kat_runner.c)
    target_link_libraries(kat_runner_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    elips_test_warnings(kat_runner_${_cv})
    add_test(NAME kat.${_cv}
             COMMAND kat_runner_${_cv}
                     "${CMAKE_CURRENT_SOURCE_DIR}/test/kat/${_vec_${_cv}}.vec")
    set_tests_properties(kat.${_cv} PROPERTIES TIMEOUT 900)
  endforeach()

  # Negative control: the runner must actually fail on a corrupted vector.
  # A test oracle that cannot fail is not an oracle, so this is not optional.
  add_test(NAME kat.detects_corruption
           COMMAND ${CMAKE_COMMAND}
                   -DRUNNER=$<TARGET_FILE:kat_runner_BLS12_381>
                   -DSRC=${CMAKE_CURRENT_SOURCE_DIR}/test/kat/bls12_381.vec
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CorruptCheck.cmake)

  # All curves, with no second implementation linked in. KSS16 has no
  # serialize/h2c layer, so those two suites skip it below.  standalone_test
  # uses the fp12/pairing API, so KSS16 skips it too.
  foreach(_cv IN LISTS ELIPS_CURVES)
    if(_cv STREQUAL "KSS16")
      continue()
    endif()
    add_executable(standalone_${_cv} test/standalone_test.c)
    target_link_libraries(standalone_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    elips_test_warnings(standalone_${_cv})
    add_test(NAME standalone.${_cv} COMMAND standalone_${_cv})
    set_tests_properties(standalone.${_cv} PROPERTIES TIMEOUT 900)
  endforeach()

  # Serialization, randomness and square roots. All BLS/BN curves; KSS16's
  # prime is 5 mod 8, where fp_sqrt (written for p = 3 mod 4) does not apply.
  foreach(_cv IN LISTS ELIPS_CURVES)
    if(_cv STREQUAL "KSS16")
      continue()
    endif()
    add_executable(serialize_test_${_cv} test/serialize_test.c)
    target_link_libraries(serialize_test_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    elips_test_warnings(serialize_test_${_cv})
    add_test(NAME serialize.${_cv} COMMAND serialize_test_${_cv})
    set_tests_properties(serialize.${_cv} PROPERTIES TIMEOUT 900)
  endforeach()

  # Hash-to-curve. On BLS12-381 these records use RFC 9380's own domain
  # separation tag, so they ARE the specification's published vectors and this
  # test is what pins interoperability. The other BLS/BN curves have no
  # registered suite, so theirs pin agreement with the Python reference.
  # KSS16 has no hash-to-curve suite.
  foreach(_cv IN LISTS ELIPS_CURVES)
    if(_cv STREQUAL "KSS16")
      continue()
    endif()
    add_executable(h2c_test_${_cv} test/h2c_test.c)
    target_link_libraries(h2c_test_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    elips_test_warnings(h2c_test_${_cv})
    add_test(NAME h2c.${_cv}
             COMMAND h2c_test_${_cv}
                     "${CMAKE_CURRENT_SOURCE_DIR}/test/kat/h2c_${_vec_${_cv}}.vec")
    set_tests_properties(h2c.${_cv} PROPERTIES TIMEOUT 900)
  endforeach()

  # Negative control, same argument as kat.detects_corruption: a runner that
  # cannot fail proves nothing about the vectors it passes.
  add_test(NAME h2c.detects_corruption
           COMMAND ${CMAKE_COMMAND}
                   -DRUNNER=$<TARGET_FILE:h2c_test_BLS12_381>
                   -DSRC=${CMAKE_CURRENT_SOURCE_DIR}/test/kat/h2c_bls12_381.vec
                   -DPATTERN=h2c_g1
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CorruptCheck.cmake)

  # Edge cases and API contracts: boundaries, the identity, degenerate group-law
  # inputs, and aliasing. Aliasing has its own section because two of the
  # original audit's defects were exactly that, and no vector file would catch
  # one -- vectors never alias their inputs and outputs.
  foreach(_cv IN LISTS ELIPS_CURVES)
    if(_cv STREQUAL "KSS16")
      continue()
    endif()
    add_executable(edge_test_${_cv} test/edge_test.c)
    target_link_libraries(edge_test_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    elips_test_warnings(edge_test_${_cv})
    add_test(NAME edge.${_cv} COMMAND edge_test_${_cv})
    set_tests_properties(edge.${_cv} PROPERTIES TIMEOUT 900)

    # The projective group law against affine arithmetic. This
    # guards a security property, not a performance one: ep2_dbl and ep2_add drive
    # ep2_in_subgroup, which validates attacker-chosen points.
    add_executable(ec_group_test_${_cv} test/ec_group_test.c)
    target_link_libraries(ec_group_test_${_cv} PRIVATE elips_arith_${_cv})
    elips_test_warnings(ec_group_test_${_cv})
    add_test(NAME ec_group.${_cv} COMMAND ec_group_test_${_cv} 4000)
    set_tests_properties(ec_group.${_cv} PROPERTIES TIMEOUT 900)
  endforeach()

  # Timing-leakage tests. Statistical, so they are noisy by nature and their
  # sample sizes are kept small enough to run on every CI build; a developer
  # investigating a specific routine runs the binary directly with a larger n.
  # BLS12-381 only in CTest: the other two exercise the same code paths at
  # different widths, and three copies of a slow statistical test is not three
  # times the information.
  add_executable(dudect_test test/dudect_test.c)
  target_link_libraries(dudect_test PRIVATE elips_arith_BLS12_381 elips_bls GMP::GMP m)
  target_compile_definitions(dudect_test PRIVATE ELIPS_DUDECT_HAS_BLS)
  elips_test_warnings(dudect_test)

  # BN-462 as well, and the reason is a real exception to the paragraph above.
  # BN G1 GLV is not the BLS12 code at a different width: it rounds against a
  # lattice basis, with wide multiplies, a rounded division and signed digits
  # carried in two's complement, none of which BLS12-381 ever executes. So it
  # gets its own measurement, and its own negative controls, because a clean
  # reading from a harness that has not been shown to work on this build says
  # nothing.
  add_executable(dudect_test_bn test/dudect_test.c)
  target_link_libraries(dudect_test_bn PRIVATE elips_arith_BN_462 GMP::GMP m)
  elips_test_warnings(dudect_test_bn)

  # Built in every configuration so the harness itself is sanitized, but only
  # RUN in un-instrumented builds. Under Asan or Ubsan the measurement is of the
  # instrumentation, not of the routine: every memory access grows a shadow
  # lookup, which changes both the mean and the variance the t-test reads.
  # A "clean" result there would be evidence of nothing.
  if(CMAKE_BUILD_TYPE STREQUAL "Asan" OR CMAKE_BUILD_TYPE STREQUAL "Ubsan"
     OR CMAKE_BUILD_TYPE STREQUAL "Msan")
    message(STATUS "dudect timing tests built but not registered under ${CMAKE_BUILD_TYPE}")
  else()
    # Two negative controls, at opposite ends, both of which FAIL if no leak is
    # found. A leakage detector that cannot detect a leak says nothing about the
    # targets it passes -- the same argument that put kat.detects_corruption in
    # the Phase 0 suite.
    #
    #   control_vartime  calls fp_inv_vartime on secrets; reads in the hundreds,
    #                    so it proves the harness finds an obvious leak.
    #   sensitivity      plants ONE extra field multiplication on one bit of the
    #                    secret; reads 30 to 60, so it proves the harness finds a
    #                    small one. It is also what keeps the decision threshold
    #                    honest: raise the threshold past a one-multiply leak and
    #                    this test starts failing.
    foreach(_t fp_mul fp_add fp_sub fp_cselect fp_inv mod_wide ep_mul ep2_mul ep2_mul_glv
               ep_mul_glv fp12_exp_gt hash_to_g1 hash_to_g2 bls_sign
               sensitivity control_vartime)
      add_test(NAME dudect.${_t} COMMAND dudect_test ${_t})
      set_tests_properties(dudect.${_t} PROPERTIES TIMEOUT 900)
    endforeach()

    # Only the routines whose code BN does not share, plus the controls.
    foreach(_t ep_mul_glv ep2_mul_glv fp12_exp_gt sensitivity control_vartime)
      add_test(NAME dudect.bn.${_t} COMMAND dudect_test_bn ${_t})
      set_tests_properties(dudect.bn.${_t} PROPERTIES TIMEOUT 900)
    endforeach()
  endif()

  # The pairing, against the independent Python oracle in
  # tools/reference/pairing_ref.py rather than against a second implementation.
  # All three curves, including BLS12-381, which had no pairing reference at all
  # while the legacy layer was the reference side (issue #17).
  foreach(_cv IN LISTS ELIPS_CURVES)
    if(_cv STREQUAL "KSS16")
      continue()
    endif()
    add_executable(pairing_test_${_cv} test/pairing_test.c)
    target_link_libraries(pairing_test_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    elips_test_warnings(pairing_test_${_cv})
    add_test(NAME pairing.${_cv}
             COMMAND pairing_test_${_cv}
                     "${CMAKE_CURRENT_SOURCE_DIR}/test/kat/pairing_${_vec_${_cv}}.vec")
    set_tests_properties(pairing.${_cv} PROPERTIES TIMEOUT 900)
  endforeach()

  # And the pairing runner must be able to fail too.
  add_test(NAME pairing.detects_corruption
           COMMAND ${CMAKE_COMMAND}
                   -DRUNNER=$<TARGET_FILE:pairing_test_BLS12_381>
                   -DSRC=${CMAKE_CURRENT_SOURCE_DIR}/test/kat/pairing_bls12_381.vec
                   -DPATTERN=pair
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CorruptCheck.cmake)

  # Subgroup membership, in both directions. The rejection direction is the
  # reason this exists: a test that is too permissive accepts attacker-chosen
  # points of small order while every other test still passes.
  foreach(_cv IN LISTS ELIPS_CURVES)
    if(_cv STREQUAL "KSS16")
      continue()
    endif()
    add_executable(subgroup_test_${_cv} test/subgroup_test.c)
    target_link_libraries(subgroup_test_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    elips_test_warnings(subgroup_test_${_cv})
    add_test(NAME subgroup.${_cv}
             COMMAND subgroup_test_${_cv}
                     "${CMAKE_CURRENT_SOURCE_DIR}/test/kat/subgroup_${_vec_${_cv}}.vec")
    set_tests_properties(subgroup.${_cv} PROPERTIES TIMEOUT 900)
  endforeach()

  add_test(NAME subgroup.detects_corruption
           COMMAND ${CMAKE_COMMAND}
                   -DRUNNER=$<TARGET_FILE:subgroup_test_BLS12_381>
                   -DSRC=${CMAKE_CURRENT_SOURCE_DIR}/test/kat/subgroup_bls12_381.vec
                   -DPATTERN=outg2 -DRELABEL=ing2
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CorruptCheck.cmake)

  # Independent verification helper (tools/verify/).
  #
  # Prints the exact pairing for crosscheck_pyecc.py to compare against py_ecc,
  # an implementation sharing no code, no author and no representation with
  # this one. BLS12-381 only, because py_ecc implements nothing else.
  add_executable(dump_pairing tools/verify/dump_pairing.c)
  target_link_libraries(dump_pairing PRIVATE elips_arith_BLS12_381 GMP::GMP)

  # The driver tools/verify/crosscheck_bls_pyecc.py uses to reach the C
  # implementation. Hex in, hex out, so the comparison stays in Python against
  # py_ecc rather than against a second C routine of ours.
  add_executable(bls_cli tools/verify/bls_cli.c)
  target_link_libraries(bls_cli PRIVATE elips_bls)
  elips_test_warnings(bls_cli)
  elips_test_warnings(dump_pairing)

  # Benchmarks (issue #15).
  #
  # Built for every curve, but NOT registered with CTest. A benchmark that runs
  # in CI becomes a test that fails when the runner is busy, and the point of
  # this harness is to tell a real regression from a noisy machine rather than
  # to conflate the two. Run it deliberately:
  #
  #   cmake --build build --target bench_BLS12_381
  #   ./build/bench_BLS12_381 --reps 15
  #   ./build/bench_BLS12_381 --json > before.json
  # The AVX-512 IFMA probe (issue #40, step 2 of #36). Not a backend and not
  # linked into anything: it measures why an IFMA multiply loses to the scalar
  # one, so step 3 starts from a number. Built only where the compiler knows
  # the instructions; it checks CPUID before using them.
  include(CheckCSourceCompiles)
  set(CMAKE_REQUIRED_FLAGS "-mavx512f -mavx512vl -mavx512ifma")
  check_c_source_compiles("
    #include <immintrin.h>
    int main(void){ __m512i z=_mm512_setzero_si512();
      z=_mm512_madd52lo_epu64(z,z,z); return _mm_cvtsi128_si64(_mm512_castsi512_si128(z))==0; }"
    ELIPS_HAVE_IFMA_INTRINSICS)
  unset(CMAKE_REQUIRED_FLAGS)
  if(ELIPS_HAVE_IFMA_INTRINSICS)
    add_executable(ifma_probe bench/ifma_probe.c bench/ifma_kernels.c)
    target_include_directories(ifma_probe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/bench)
    target_compile_options(ifma_probe PRIVATE -mavx512f -mavx512vl -mavx512ifma)
    elips_test_warnings(ifma_probe)
  endif()

  foreach(_cv IN LISTS ELIPS_CURVES)
    if(_cv STREQUAL "KSS16")
      continue()  # bench.c uses the Fp2/GLV API KSS16 does not have
    endif()
    add_executable(bench_${_cv} bench/bench.c)
    target_link_libraries(bench_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    # The signature layer is BLS12-381 only, so only that benchmark carries
    # the bls_sign and bls_verify rows. They are the two numbers the README
    # quotes, so they are measured by the same interleaved harness as the
    # primitives rather than by hand on the side.
    if(_cv STREQUAL "BLS12_381")
      target_link_libraries(bench_${_cv} PRIVATE elips_bls)
      target_compile_definitions(bench_${_cv} PRIVATE ELIPS_BENCH_HAS_BLS)
    endif()
    elips_test_warnings(bench_${_cv})
  endforeach()

  # Group-law properties, built for every curve. The GLV routines differ by family (four
  # dimensions on BLS12 G2, two on BN G2 and on BLS12 G1), so a single-curve
  # build would leave most of them untested. KSS16 has no GLV, but the plain
  # group-law properties still apply.
  foreach(_cv IN LISTS ELIPS_CURVES)
    if(_cv STREQUAL "KSS16")
      continue()  # ec_test.c exercises the GLV/Fp2 API KSS16 does not have
    endif()
    add_executable(ec_test_${_cv} test/ec_test.c)
    target_link_libraries(ec_test_${_cv} PRIVATE elips_arith_${_cv} GMP::GMP)
    elips_test_warnings(ec_test_${_cv})
    add_test(NAME ec.properties.${_cv} COMMAND ec_test_${_cv})
    set_tests_properties(ec.properties.${_cv} PROPERTIES TIMEOUT 900)
  endforeach()

endif()

# ------------------------------------------------------------------ examples
# Runnable demonstrations of the consumer-facing API, built for the selected
# curve. They are also tests: CI runs each one and requires exit 0, so an API
# change that breaks a caller breaks the build rather than rotting quietly in a
# README.
option(ELIPS_BUILD_EXAMPLES "Build the example programs" ON)
# KSS16 has no Fp2 twist, hash-to-curve or serialization layer, and the
# examples exercise exactly those, so there is nothing to build for it.
if(ELIPS_BUILD_EXAMPLES AND NOT ELIPS_CURVE STREQUAL "KSS16")
  set(ELIPS_EXAMPLES pairing hash bls)
  set(_ex_pairing 01_pairing.c)
  set(_ex_hash    02_hash_and_serialize.c)
  set(_ex_bls     03_bls_signature.c)
  foreach(_ex IN LISTS ELIPS_EXAMPLES)
    add_executable(elips_example_${_ex} examples/${_ex_${_ex}})
    target_link_libraries(elips_example_${_ex} PRIVATE elips_arith_${ELIPS_CURVE})
    target_compile_options(elips_example_${_ex} PRIVATE -Wall -Wextra)
    if(ELIPS_WERROR)
      target_compile_options(elips_example_${_ex} PRIVATE -Werror)
    endif()
    set_target_properties(elips_example_${_ex} PROPERTIES
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/examples")
    if(ELIPS_BUILD_TESTS)
      add_test(NAME example.${_ex} COMMAND elips_example_${_ex})
      set_tests_properties(example.${_ex} PROPERTIES TIMEOUT 900)
    endif()
  endforeach()
endif()

# ------------------------------------------------------------------- install
include(GNUInstallDirs)
install(TARGETS elips_arith_${ELIPS_CURVE} EXPORT elipsTargets
  LIBRARY  DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE  DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME  DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/include/elips
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
        FILES_MATCHING PATTERN "*.h")
install(EXPORT elipsTargets
        FILE ELiPSTargets.cmake NAMESPACE ELiPS::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/ELiPS)

include(CMakePackageConfigHelpers)
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/ELiPSConfigVersion.cmake"
  VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/ELiPSConfig.cmake"
"# ELiPS has no runtime dependencies. GMP is used by its test suite only.
include(\"\${CMAKE_CURRENT_LIST_DIR}/ELiPSTargets.cmake\")

# The library is built per curve, so its exported name carries one.
# ELiPS::arith is the stable alias a consumer links against, and
# ELiPS_CURVE says which curve this installation was built for.
set(ELiPS_CURVE \"${ELIPS_CURVE}\")
if(NOT TARGET ELiPS::arith)
  add_library(ELiPS::arith ALIAS ELiPS::elips_arith_${ELIPS_CURVE})
endif()
# ELiPS::elips named the runtime-curve mpz layer, retired by issue #17. Kept as
# an alias so an existing consumer still configures; it now resolves to the
# same library as ELiPS::arith.
if(NOT TARGET ELiPS::elips)
  add_library(ELiPS::elips ALIAS ELiPS::elips_arith_${ELIPS_CURVE})
endif()
")
install(FILES
  "${CMAKE_CURRENT_BINARY_DIR}/ELiPSConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/ELiPSConfigVersion.cmake"
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/ELiPS)

message(STATUS "ELiPS ${PROJECT_VERSION}  build=${CMAKE_BUILD_TYPE}  GMP=${GMP_VERSION}")
