# QC2 Library - Documentation

## Project Overview

**QC2** is a high-performance, precision-agnostic quantum computing simulation library written in C. It was developed to provide a robust foundation for simulating quantum circuits with an emphasis on performance, accuracy, and code clarity.

## Origin and Evolution

The project started as a basic quantum simulation tool and has evolved into a highly optimized library capable of handling complex multi-qubit operations and exhaustive state verification.

**Key Modifications:**

- Refactored from individual qubits to a unified **State Vector** (`Qc2Register`) architecture to support entanglement.
- Abstracted floating-point precision using `qc2_float` and `qc2_complex` types.
- Implemented a comprehensive test suite with parametric sweeps for universal gates.

## Architecture

### Initialization & Memory Management

**Important Lifecycle:**

1. **Initialize**: `qc2_init()` must be called once (thread-safe). Returns `1` on success, `0` on failure (e.g., memory allocation).

2. **Usage**: create/manipulate registers.

3. **Cleanup**: `qc2_destroy()` frees dynamic tables.

### Quantum Register

The core structure is `Qc2Register`, representing a system of $N$ qubits.

- **State Vector:** Stores $2^N$ complex amplitudes (`qc2_complex`).
- **Memory Layout:** Contiguous array, 64-byte aligned using ISO C11 `aligned_alloc` (or `_aligned_malloc` on Windows) to maximize CPU cache efficiency and AVX vectorization potential.

### Precision Abstraction

The library supports seamless switching between precisions via compile-time constants:

- **`QC2_USE_FLOAT`**: Standard `float` (fastest, lower precision).
- **`QC2_USE_DOUBLE`**: Standard `double` (balanced).
- **`QC2_USE_LONG_DOUBLE`**: Extended precision `long double` (highest accuracy).

Defined via `qc2_float`, `qc2_complex` types and `QC2_*` macros (`QC2_SIN`, `QC2_PI`, `QC2_1_0`, etc.).

## Optimizations

### 1. Algorithmic Bit-Insertion

Gate operations use a highly optimized single-loop approach that iterates over $N/2$ pairs of amplitudes. This avoids branching logic dependent on qubit indices.

- **Formulation:** Instead of iterating all $2^N$ states and checking bits, we iterate $0 \dots 2^{N-1}-1$ and "insert" the target bit via bitwise operations:

  ```c
  idx0 = (i & mask_low) | ((i & mask_high) << 1);
  idx1 = idx0 | target_bit;
  ```

- **Benefit:** Guarantees perfect partitionability for parallel execution.

### 2. OpenMP Parallelism

All core operations, including register initialization and gate application, are guarded with `#pragma omp parallel for`. This ensures that for large qubit counts:

- Initialization time is reduced.

- Gate application scales linearly with thread count.

### 3. Trigonometric Caching (Opt-In, Linearly Interpolated)

When compiled with `USE_TRIG_TABLES=1` (default `0`, using exact `libm` calls), rotation gates (`RX`, `RY`, `RZ`, `U3`) utilize a pre-computed lookup table (`sin_table`) with high resolution (default 360,000 entries + 1 guard entry) and linear interpolation.

**Memory Optimization:** The library uses a *single* sine table for all trigonometric functions. `cos(x)` is calculated as `sin(x + \pi/2)` by shifting the index, effectively halving the memory footprint for lookup tables.

### 4. Compiler Optimization

The build system enables aggressive optimizations:

- `-O3`: Max optimization level.
- `-march=native`: Instructions tuned for the host CPU (AVX2, AVX-512).
- `-flto`: Link Time Optimization.

## Platform and Build

**Platform:** **64-bit only** (enforced at compile time via `_Static_assert`/`static_assert`). Supports Linux (Ubuntu/Debian), Windows (MSVC via CMake, MSYS2 MinGW64/CLANG64), and BSD (FreeBSD/NetBSD/OpenBSD).

**Build Systems:** `Makefile` (GNU Make on Linux, BSD, and MSYS2) and `CMakeLists.txt` (CMake/Ninja for Windows MSVC).

```bash
# Standard Test Run
make test

# High Precision with Custom Step
make test PRECISION=LONG_DOUBLE U3_TEST_STEP_DEG=1
```

### Configuration Variables

You can pass these variables to `make` to configure the build (e.g., `make test PRECISION=FLOAT`).

| Variable | Default | Description |
| :--- | :--- | :--- |
| `COMPILER` | `gcc` | C Compiler to use (`gcc` or `clang`). |
| `PRECISION` | `DOUBLE` | Floating point precision: `FLOAT`, `DOUBLE`, `LONG_DOUBLE`. |
| `OPENMP` | `1` | Enable OpenMP parallelization (`1` or `0`). |
| `OPENCL` | `0` | Enable OpenCL acceleration (`1` or `0`). |
| `OPENCL_VERSION` | `200` | OpenCL target version (e.g. `120` for 1.2, `200` for 2.0). |
| `ALIGNED_MEMORY` | `1` | Enable aligned memory allocation (`1` or `0`). |
| `USE_TRIG_TABLES` | `0` | Use linearly interpolated lookup tables for trigonometry (`1` or `0`). |
| `DEBUG` | `0` | Enable debug symbols and disable optimizations (`1` or `0`). |
| `PORTABLE` | `0` | Omit `-march=native` in release builds for portable/VM binaries (`1` or `0`). |
| `SANITIZE` | `0` | Enable AddressSanitizer and UndefinedBehaviorSanitizer (`1` or `0`). |
| `TSAN` | `0` | Enable ThreadSanitizer (`1` or `0`; mutually exclusive with `SANITIZE=1`). `make sanitize-tsan` runs with `OPENMP=0` to avoid false positives from uninstrumented system OpenMP runtimes. |
| `U3_TEST_STEP_DEG` | `10` | Step size (degrees) for U3 sweep test. |

> [!NOTE]
> **OpenCL Restrictions:**
>
> - `LONG_DOUBLE` precision is **NOT** supported when `OPENCL=1`.
> - The library automatically detects and optimizes for OpenCL versions both `< 2.0` and `>= 2.0`.

## Testing Strategy

Tests are located in `tests/test_suite.c`.

- **Unit Tests:** Verify individual gates (Pauli, Hadamard, Phase, CNOT, etc.) against expected probabilities.
- **Combinatorial Sweep:** The `U3` gate is tested against millions of parameter combinations ($\theta, \phi, \lambda$) to ensure numerical stability across the Bloch sphere.
- **Tolerance:** Comparisons use precision-aware `QC2_TEST_TOLERANCE` (`1e-4f` for `FLOAT`; `1e-10` for `DOUBLE` and `1e-12L` for `LONG_DOUBLE` with `libm`, or `1e-8` with `USE_TRIG_TABLES=1`).

## Documentation

The project uses **Doxygen** to generate API documentation.

- **Process:**
  1. Header files (`.h`) document public APIs.
  2. Source files (`.c`) document internal implementations.
  3. `make doc` generates HTML documentation in `bld/doc/html`.

## Code Structure (For AI Reference)

### File Organization

| File | Purpose |
|------|---------|
| `inc/qc2.h` | Public API declarations (`QC2_API`, C11 & C++17 compatible), type definitions, constants, ABI checks |
| `bld/qc2_config.h` | Auto-generated build configuration header (gitignored) enforcing ABI match |
| `inc/qc2_internal.h` | Internal function declarations, OpenCL interfaces |
| `qc2.pc.in` | `pkg-config` template generating `bld/qc2.pc` for `make install` / CMake install |
| `scripts/full_compile.sh` | Convenience script running clean build, `cppcheck`, coverage, and Doxygen |
| `tests/data/` | QML binary datasets (`train_samples.bin`, `test_samples.bin`) |
| `src/qc2_core.c` | Register management, initialization, measurement, `qc2_sync_host()`, utilities |
| `src/qc2_gates.c` | Gate implementations (single, multi-qubit) |
| `src/qc2_opencl.c` | OpenCL gate, `swap`/`iswap`, `collapse_measure_bit`/`scale_state`, and reduction kernels (`QC2_CACHE_VERSION = 3`) |

### Implementation Patterns

- **Standard**: Built with strict ISO C11 (`-std=c11`), 64-bit only, C++17 header compatible (`extern "C"` + `std::complex<T>`), MSVC C compatible (`_Fcomplex`/`_Dcomplex`/`_Lcomplex` via `qc2_c*` inline helpers), and checked with `cppcheck --std=c11`.
- **ABI Protection**: `Makefile` generates `qc2_config.h` (gitignored); `qc2.h` auto-includes it when present to apply matching defaults and reject mismatched `QC2_USE_*` flags at compile time.
- **Namespace & Symbol Visibility**: All public functions use `QC2_API` + `qc2_*` (`__declspec(dllexport)`/`dllimport` on Windows, default visibility on GCC/Clang), public types use `Qc2Register` / `qc2_float` / `qc2_complex`, public macros use `QC2_*`, and non-static internal helpers use `qc2_internal_*`.
- **OpenCL Host Sync**: `qc2_get_prob_zero()`, `qc2_get_prob_one()`, and `qc2_fidelity()` run work-group reductions directly on the GPU when `device_dirty` is set. Always call `qc2_sync_host(reg)` before reading `reg->amplitudes` directly on host.
- **Bit-insertion & Cache Blocking**: `apply_1q_gate()` uses O(N/2) bit-insertion for small registers and 4096-amplitude cache blocking (`QC2_CACHE_BLOCK_BITS = 12`) for `dim >= 8192` on both low and high qubits; `apply_controlled_gate()` cache-blocks all 4 `(control, target)` regimes for `dim >= 16384`; `qc2_hadamard_row()` / `qc2_walsh()` fuse low-qubit Hadamard layers into one parallel cache-local pass.
- **1-Qubit Gate Fusion**: `Qc2Gate1Q`, `qc2_fuse_1q()`, `qc2_apply_1q_matrix()`, `qc2_apply_fused_1q_sequence()`, and `qc2_apply_controlled_1q_matrix()` compose consecutive single-qubit gates into a single pass (also used by `qc2_measure_basis()` for Y-basis measurement).
- **OpenMP**: `#pragma omp parallel for` on all loops over state vector
- **Memory**: 64-byte aligned using ISO C11 `aligned_alloc` (or `_aligned_malloc` on Windows)
- **Types**: `qc2_float` (real), `qc2_complex` (complex) - precision abstracted via `QC2_*` macros

### Adding New Gates

1. Declare in `inc/qc2.h` with Doxygen comments including matrix
2. Implement in `src/qc2_gates.c` using `apply_1q_gate()` or `apply_controlled_gate()`
3. Add OpenCL kernel in `src/qc2_opencl.c` if GPU support needed
4. Add test in `tests/test_suite.c`

### Precision Constants

Use `QC2_*` macros defined in `qc2.h`: `QC2_0_0`, `QC2_0_25`, `QC2_0_5`, `QC2_0_75`, `QC2_1_0`, `QC2_2_0`, `QC2_4_0`, `QC2_PI`, `QC2_E`, etc.
