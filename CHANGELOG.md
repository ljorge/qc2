# Changelog

All notable changes to this project are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [2.2.0] - 2026-12-27

### Added
- **Native OpenCL kernels (`QC2_CACHE_VERSION = 3`)**: added `apply_swap_gate`, `apply_iswap_gate`, `collapse_measure_bit`, and `scale_state` kernels so `qc2_swap()`, `qc2_iswap()`, `qc2_measure()`, and `qc2_normalize()` execute directly on GPU when `device_dirty` is set without full state-vector Host↔GPU round-trips.
- **`qc2_apply_controlled_1q_matrix()` API**: applies an arbitrary finite controlled 2×2 unitary matrix in a single pass, backed by `apply_controlled_gate()`.
- **Expanded tests**: added controlled-gate cache-blocking coverage (all 4 regimes on 14 qubits), `qc2_apply_controlled_1q_matrix()` checks, dirty `qc2_normalize()`, 13-qubit OpenMP `qc2_partial_trace()`, and a secondary-thread lazy RNG independence test in `tests/thread_safety.c`.

### Changed
- **Controlled-gate CPU cache blocking**: `apply_controlled_gate()` now uses 4096-amplitude cache blocking across all 4 `(control, target)` regimes for registers with `dim >= 16384`.
- **OpenMP `qc2_partial_trace()` & `qc2_cnorm2()`**: parallelized `qc2_partial_trace()` for large registers (`full_dim >= 4096`, `reduced_dim <= 65536`) and replaced `QC2_CABS(z) * QC2_CABS(z)` with `qc2_cnorm2(z)` (`re*re + im*im`) across hot paths.
- **Exhaustive CI workflow**: made `.github/workflows/ci-exhaustive.yml` a full self-contained superset of `ci.yml` by adding `static-analysis-shared-and-cpp` (`nm` linker namespace check, `cppcheck`, strict Doxygen, and `all shared test-cpp` across `gcc`/`clang` × `FLOAT`/`DOUBLE`/`LONG_DOUBLE`), and split the 2 slow Ubuntu OpenCL PoCL shards (160 combinations each) into 8 shards of 40 combinations (`precision × opencl_version`) for faster wall-clock execution.
- **Header cleanup**: normalized file header comments from `// QC v2.0` to `// QC2`.

### Fixed
- **Per-thread lazy RNG seeding**: moved lazy thread-local seeding into `qc2_ensure_rng_seeded()` called from `qc2_rand_float()` and `qc2_init()` using a locked monotonic sequence counter mixed via SplitMix64, preventing secondary threads from sharing the default fixed seed when only `main` calls `qc2_init()`.
- **Remaining `cppcheck` style warning**: removed the always-true `use_cpu_blocking` variable in `qc2_hadamard_row()` when `QC2_USE_OPENCL` is undefined.
- **OpenCL teardown queue draining**: added `clFinish(cl_queue)` under `qc2_cl_lock()` in `qc2_internal_cleanup_opencl()` and `qc2_internal_opencl_free_register()` before releasing device buffers, kernels, command queue, and context to prevent PoCL worker-thread races on exit.

## [2.1.0] - 2026-12-27

### Added
- **1-qubit gate fusion API**: added `Qc2Gate1Q`, `qc2_fuse_1q()`, `qc2_apply_1q_matrix()`, and `qc2_apply_fused_1q_sequence()` to compose consecutive single-qubit gates into a single state-vector pass (also used in `qc2_measure_basis()` for Y-basis rotation).
- **`qc2_sqrt_y()` gate**: added the Square-Root of Y gate ($\sqrt{Y} = e^{i\pi/4} R_Y(\pi/2)$) with unit tests verifying matrix amplitudes, $(\sqrt{Y})^2 = Y$, $(\sqrt{Y})^4 = I$, and invalid input handling.
- **`qc2_cu()`, `qc2_cu2()`, and `qc2_cu3()` gates**: added the universal 4-parameter controlled unitary `qc2_cu(theta, phi, lambda, gamma)` with `qc2_cu2()` and `qc2_cu3()` implemented as 1-line `QC2_API` delegating wrappers, plus unit tests covering phase kickback, `CRZ` equivalence, and non-finite input rejection.
- **Quantum algorithm verification tests**: added `tests/grover_search.c` (2-qubit exact `P=1.0` and 3-qubit exact `P=121/128`), `tests/qpe_test.c` (4-counting-qubit QPE via `qc2_cp` and `qc2_cu` `lambda`/`gamma` modes), and `tests/teleportation.c` (mid-circuit collapse, conditional Pauli corrections, full amplitude & partial-trace checks), wired into both `Makefile` and `CMakeLists.txt`.
- **Pearson chi-squared ($\chi^2$) statistical measurement tests**: deterministic tests in `tests/test_suite.c` verifying Born-rule sampling for balanced 1-qubit (`H|0>`), asymmetric 1-qubit (`RY(2π/3)|0>`), and 2-qubit product distributions.

### Changed
- **CPU cache blocking**: `apply_1q_gate()` now uses 4096-amplitude cache blocks for large registers (`dim >= 8192`, low and high qubits), and `qc2_hadamard_row()` / `qc2_walsh()` fuse low-qubit Hadamard layers into a single cache-local parallel pass.
- **Gate alias deduplication & docs**: delegated `qc2_sqrt_z()` to `qc2_phase()` and `qc2_cu1()` to `qc2_cp()`, converted the 5 remaining `#define` aliases (`qc2_i`, `qc2_swap_not`, `qc2_cswap`, `qc2_sqrt_cx`, `qc2_toffoli_gate`) into exported 1-line `QC2_API` wrapper functions (strictly additive, `v2.x` ABI-compatible), and updated alias documentation in `inc/qc2.h` and `README.md`.

## [2.0.0] - 2026-12-27

### Added
- **ISO C11 & 64-bit platform enforcement**: strict `-std=c11` compilation and compile-time 64-bit checks across C and C++ headers.
- **C++17 header compatibility**: `extern "C"`, `std::complex<T>` mapping, and portable `qc2_c*` inline helpers verified by `tests/cpp_compat.cpp`.
- **ABI guard**: auto-generated `bld/qc2_config.h` validating precision, OpenCL, and build flags against the compiled library.
- **OpenCL 2-qubit/3-qubit & GPU reduction kernels**: arbitrary 4×4 2-qubit unitary, Toffoli, Fredkin, and CCZ kernels, plus GPU work-group reductions for `qc2_get_prob_zero()`, `qc2_get_prob_one()`, and `qc2_fidelity()` with versioned binary kernel cache (`QC2_CACHE_VERSION = 2`).
- **Explicit host sync API**: added `qc2_sync_host(Qc2Register *reg)` to synchronize dirty OpenCL device buffers before direct host reads of `reg->amplitudes`.
- **Shared library & packaging**: `libqc2.so` (SONAME `libqc2.so.2`), `make install`/`uninstall`, `pkg-config` (`qc2.pc`), CMake exports (`qc2::qc2`, `qc2::qc2_shared`), and Windows MSVC DLL support (`QC2_API` export/import generating `qc2.dll` + `bell_state_shared` test).
- **Sanitizers & quality checks**: `make sanitize`, `make sanitize-asan`, `make sanitize-tsan`, `cppcheck --std=c11`, linker namespace verification, and zero-warning Doxygen documentation.
- **Multi-OS CI/CD**:
  - Fast default workflow (`.github/workflows/ci.yml`): Ubuntu x64, 12 parallel jobs (`timeout-minutes: 5`).
  - Manual exhaustive workflow (`.github/workflows/ci-exhaustive.yml`): 20 sharded jobs covering 1,340 build/flag combinations across Ubuntu, Windows MSVC, Windows MSYS2, FreeBSD, NetBSD, and OpenBSD.
  - Upgraded GitHub Actions checkout to `actions/checkout@v7` (Node 24).

### Changed
- **Repository layout**: organized into `inc/`, `src/`, `bld/`, `tests/`, and `scripts/` (including `scripts/full_compile.sh`).
- **Full namespace**: prefixed all public functions with `qc2_`, types with `Qc2*`/`qc2_*`, macros with `QC2_*`, and non-static internal helpers with `qc2_internal_*`.
- **Test linking**: Makefile test binaries link directly against `bld/lib/libqc2.a` so `make all shared test` runs cleanly without `LD_LIBRARY_PATH`.
- **MSVC OpenMP compatibility**: canonical pre-declared OpenMP loop variables for MSVC `/openmp:llvm` in C11 mode.

### Fixed
- Hardened core, gate, OpenCL backend, and edge-case handling (NaN/Inf rejection, partition validation in `qc2_partial_trace()`, zero-norm/unnormalized measurement handling, and `thread_safety` fixes).
- Eliminated all `cppcheck` style warnings by making file-local helpers `static` in `src/qc2_core.c` and covering `qc2_cconj()` in tests.
- Fixed Doxygen warnings and scoped `Doxyfile` strictly to `inc/` and `src/`.
- Fixed BSD portability issues (`llvm-ar`/`gcc-ar`/`ar` auto-detection, `LTO=0` toggle for FreeBSD/NetBSD GCC and NetBSD Clang, OpenBSD `g++` dependency, MSYS2 OpenMP packages).
