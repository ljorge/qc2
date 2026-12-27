// QC2
// This library is free software; you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
// This library is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
// You should have received a copy of the GNU Lesser General Public License along with this library; if not, see <https://www.gnu.org/licenses/>.
#if !defined(QC2_H)
#define QC2_H

#if defined(__cplusplus)
#include <cmath>
#include <complex>
#include <cstddef>
static_assert(sizeof(void *) >= 8 && sizeof(size_t) >= 8, "QC2 only supports 64-bit platforms.");
#else
#include <complex.h>
#include <math.h>
#include <stddef.h>
_Static_assert(sizeof(void *) >= 8 && sizeof(size_t) >= 8, "QC2 only supports 64-bit platforms.");
#endif

#if defined(__has_include)
    #if __has_include(<qc2_config.h>)
        #include <qc2_config.h>
    #endif
#endif

#if defined(QC2_CONFIG_H)
    /* Precision auto-selection and ABI guard */
    #if !defined(QC2_USE_FLOAT) && !defined(QC2_USE_DOUBLE) && !defined(QC2_USE_LONG_DOUBLE)
        #if QC2_CONFIG_PRECISION_FLOAT
            #define QC2_USE_FLOAT
        #elif QC2_CONFIG_PRECISION_DOUBLE
            #define QC2_USE_DOUBLE
        #elif QC2_CONFIG_PRECISION_LONG_DOUBLE
            #define QC2_USE_LONG_DOUBLE
        #endif
    #else
        #if (defined(QC2_USE_FLOAT) && !QC2_CONFIG_PRECISION_FLOAT) || \
            (defined(QC2_USE_DOUBLE) && !QC2_CONFIG_PRECISION_DOUBLE) || \
            (defined(QC2_USE_LONG_DOUBLE) && !QC2_CONFIG_PRECISION_LONG_DOUBLE)
            #error "QC2 ABI mismatch: precision macro does not match built libqc2.a (see qc2_config.h)."
        #endif
    #endif

    /* OpenCL auto-selection and ABI guard */
    #if QC2_CONFIG_OPENCL
        #if !defined(QC2_USE_OPENCL)
            #define QC2_USE_OPENCL
        #endif
    #else
        #if defined(QC2_USE_OPENCL)
            #error "QC2 ABI mismatch: QC2_USE_OPENCL defined, but libqc2.a was built with OPENCL=0 (see qc2_config.h)."
        #endif
    #endif

    /* Memory alignment and trig table defaults */
    #if !QC2_CONFIG_ALIGNED_MEMORY && !defined(QC2_NO_ALIGNED_MEMORY)
        #define QC2_NO_ALIGNED_MEMORY
    #endif
    #if QC2_CONFIG_TRIG_TABLES && !defined(QC2_USE_TRIG_TABLES)
        #define QC2_USE_TRIG_TABLES
    #endif
#endif

#if defined(QC2_USE_OPENCL)
#include <CL/cl.h>
#endif

// ***************************************************************************
// Floating point precision settings
#if !defined(QC2_USE_FLOAT) && !defined(QC2_USE_DOUBLE) && !defined(QC2_USE_LONG_DOUBLE)
    #error "Precision not defined. Please define QC2_USE_FLOAT, QC2_USE_DOUBLE, or QC2_USE_LONG_DOUBLE."
#endif

// Use OpenMP for parallel processing
//#define QC2_USE_OPENMP

// Use OpenCL for GPU acceleration
//#define QC2_USE_OPENCL

#if defined(QC2_USE_OPENCL) && defined(QC2_USE_LONG_DOUBLE)
    #error "OpenCL does not support 'long double' precision. Please use FLOAT or DOUBLE."
#endif

// Use Aligned Memory (default for AVX/SIMD)
#if !defined(QC2_NO_ALIGNED_MEMORY)
    #define QC2_ALIGNED_MEMORY
#endif

// Use Trig Tables
//#define QC2_USE_TRIG_TABLES

// ***************************************************************************

#if defined(QC2_USE_FLOAT)
    typedef float qc2_float;
    #if defined(__cplusplus)
        typedef std::complex<float> qc2_complex;
    #elif defined(_MSC_VER)
        typedef _Fcomplex qc2_complex;
    #else
        typedef float _Complex qc2_complex;
    #endif

    #define QC2_0_0 0.0f
    #define QC2_0_25 0.25f
    #define QC2_0_5 0.5f
    #define QC2_0_75 0.75f
    #define QC2_1_0 1.0f
    #define QC2_2_0 2.0f
    #define QC2_4_0 4.0f
    #define QC2_180_0 180.0f
    #define QC2_TEST_TOLERANCE 1e-4f
    #define QC2_EPSILON 1e-6f
    #define QC2_PRINT_THRESHOLD 0.0001f

    #if defined(__cplusplus)
        #define QC2_SIN std::sin
        #define QC2_COS std::cos
        #define QC2_SQRT std::sqrt
        #define QC2_FMOD std::fmod
        #define QC2_CABS std::abs
        #define QC2_ABS std::fabs
        #define QC2_CREAL std::real
        #define QC2_CIMAG std::imag
        #define QC2_CEXP std::exp
        #define QC2_I qc2_complex(0.0f, 1.0f)
    #else
        #define QC2_SIN sinf
        #define QC2_COS cosf
        #define QC2_SQRT sqrtf
        #define QC2_FMOD fmodf
        #define QC2_CABS cabsf
        #define QC2_ABS fabsf
        #define QC2_CREAL crealf
        #define QC2_CIMAG cimagf
        #define QC2_CEXP cexpf
        #define QC2_I _Complex_I
    #endif
    #if defined(_MSC_VER) && !defined(__cplusplus)
        #undef QC2_I
        #define QC2_I _FCbuild(0.0f, 1.0f)
    #endif
    #define QC2_PI 3.14159265358979323846f
    #define QC2_E 2.71828182845904523536f
    #define QC2_FMT "f"

#elif defined(QC2_USE_DOUBLE)
    typedef double qc2_float;
    #if defined(__cplusplus)
        typedef std::complex<double> qc2_complex;
    #elif defined(_MSC_VER)
        typedef _Dcomplex qc2_complex;
    #else
        typedef double _Complex qc2_complex;
    #endif

    #define QC2_0_0 0.0
    #define QC2_0_25 0.25
    #define QC2_0_5 0.5
    #define QC2_0_75 0.75
    #define QC2_1_0 1.0
    #define QC2_2_0 2.0
    #define QC2_4_0 4.0
    #define QC2_180_0 180.0
    #if defined(QC2_USE_TRIG_TABLES)
        #define QC2_TEST_TOLERANCE 1e-8
    #else
        #define QC2_TEST_TOLERANCE 1e-10
    #endif
    #define QC2_EPSILON 1e-12
    #define QC2_PRINT_THRESHOLD 0.0001

    #if defined(__cplusplus)
        #define QC2_SIN std::sin
        #define QC2_COS std::cos
        #define QC2_SQRT std::sqrt
        #define QC2_FMOD std::fmod
        #define QC2_CABS std::abs
        #define QC2_ABS std::fabs
        #define QC2_CREAL std::real
        #define QC2_CIMAG std::imag
        #define QC2_CEXP std::exp
        #define QC2_I qc2_complex(0.0, 1.0)
    #else
        #define QC2_SIN sin
        #define QC2_COS cos
        #define QC2_SQRT sqrt
        #define QC2_FMOD fmod
        #define QC2_CABS cabs
        #define QC2_ABS fabs
        #define QC2_CREAL creal
        #define QC2_CIMAG cimag
        #define QC2_CEXP cexp
        #define QC2_I _Complex_I
    #endif
    #if defined(_MSC_VER) && !defined(__cplusplus)
        #undef QC2_I
        #define QC2_I _Cbuild(0.0, 1.0)
    #endif
    #define QC2_PI 3.14159265358979323846
    #define QC2_E 2.71828182845904523536
    #define QC2_FMT "lf"

#elif defined(QC2_USE_LONG_DOUBLE)
    typedef long double qc2_float;
    #if defined(__cplusplus)
        typedef std::complex<long double> qc2_complex;
    #elif defined(_MSC_VER)
        typedef _Lcomplex qc2_complex;
    #else
        typedef long double _Complex qc2_complex;
    #endif

    #define QC2_0_0 0.0L
    #define QC2_0_25 0.25L
    #define QC2_0_5 0.5L
    #define QC2_0_75 0.75L
    #define QC2_1_0 1.0L
    #define QC2_2_0 2.0L
    #define QC2_4_0 4.0L
    #define QC2_180_0 180.0L
    #if defined(QC2_USE_TRIG_TABLES)
        #define QC2_TEST_TOLERANCE 1e-8L
    #else
        #define QC2_TEST_TOLERANCE 1e-12L
    #endif
    #define QC2_EPSILON 1e-15L
    #define QC2_PRINT_THRESHOLD 0.0001L

    #if defined(__cplusplus)
        #define QC2_SIN std::sin
        #define QC2_COS std::cos
        #define QC2_SQRT std::sqrt
        #define QC2_FMOD std::fmod
        #define QC2_CABS std::abs
        #define QC2_ABS std::fabs
        #define QC2_CREAL std::real
        #define QC2_CIMAG std::imag
        #define QC2_CEXP std::exp
        #define QC2_I qc2_complex(0.0L, 1.0L)
    #else
        #define QC2_SIN sinl
        #define QC2_COS cosl
        #define QC2_SQRT sqrtl
        #define QC2_FMOD fmodl
        #define QC2_CABS cabsl
        #define QC2_ABS fabsl
        #define QC2_CREAL creall
        #define QC2_CIMAG cimagl
        #define QC2_CEXP cexpl
        #define QC2_I _Complex_I
    #endif
    #if defined(_MSC_VER) && !defined(__cplusplus)
        #undef QC2_I
        #define QC2_I _LCbuild(0.0L, 1.0L)
    #endif
    #define QC2_PI 3.14159265358979323846264338327950288419716939937510L
    #define QC2_E 2.71828182845904523536028747135266249775724709369995L
    #define QC2_FMT "Lf"
#else
    #error "No precision defined. Please define QC2_USE_FLOAT, QC2_USE_DOUBLE, or QC2_USE_LONG_DOUBLE."
#endif

// Constants
#define QC2_PI_HALF (QC2_PI / QC2_2_0)
#define QC2_PI_QUARTER (QC2_PI / QC2_4_0)
#define QC2_PI_DOUBLE (QC2_PI * QC2_2_0)

// Portable complex arithmetic helpers (C11, MSVC C _Complex structs, and C++17 std::complex)
static inline qc2_complex qc2_cmplx(qc2_float re, qc2_float im) {
#if defined(__cplusplus)
    return qc2_complex(re, im);
#elif defined(_MSC_VER)
    #if defined(QC2_USE_FLOAT)
        return _FCbuild(re, im);
    #elif defined(QC2_USE_DOUBLE)
        return _Cbuild(re, im);
    #else
        return _LCbuild(re, im);
    #endif
#else
    return (qc2_complex)(re + im * _Complex_I);
#endif
}

static inline qc2_complex qc2_cfrom_real(qc2_float re) {
    return qc2_cmplx(re, QC2_0_0);
}

static inline qc2_complex qc2_cadd(qc2_complex a, qc2_complex b) {
#if defined(_MSC_VER) && !defined(__cplusplus)
    return qc2_cmplx(QC2_CREAL(a) + QC2_CREAL(b), QC2_CIMAG(a) + QC2_CIMAG(b));
#else
    return a + b;
#endif
}

static inline qc2_complex qc2_csub(qc2_complex a, qc2_complex b) {
#if defined(_MSC_VER) && !defined(__cplusplus)
    return qc2_cmplx(QC2_CREAL(a) - QC2_CREAL(b), QC2_CIMAG(a) - QC2_CIMAG(b));
#else
    return a - b;
#endif
}

static inline qc2_complex qc2_cneg(qc2_complex a) {
#if defined(_MSC_VER) && !defined(__cplusplus)
    return qc2_cmplx(-QC2_CREAL(a), -QC2_CIMAG(a));
#else
    return -a;
#endif
}

static inline qc2_complex qc2_cmul(qc2_complex a, qc2_complex b) {
#if defined(_MSC_VER) && !defined(__cplusplus)
    qc2_float ar = QC2_CREAL(a), ai = QC2_CIMAG(a);
    qc2_float br = QC2_CREAL(b), bi = QC2_CIMAG(b);
    return qc2_cmplx(ar * br - ai * bi, ar * bi + ai * br);
#else
    return a * b;
#endif
}

static inline qc2_complex qc2_cscale(qc2_complex a, qc2_float s) {
#if defined(_MSC_VER) && !defined(__cplusplus)
    return qc2_cmplx(QC2_CREAL(a) * s, QC2_CIMAG(a) * s);
#else
    return a * s;
#endif
}

static inline qc2_complex qc2_cconj(qc2_complex a) {
    return qc2_cmplx(QC2_CREAL(a), -QC2_CIMAG(a));
}

/**
 * @brief Represents the state of a quantum system with N qubits.
 *
 * The state is stored as a vector of 2^N complex amplitudes using little-endian
 * bit indexing (qubit @c k corresponds to bit mask @c 1<<k ).
 * Multi-qubit gate matrices in this documentation use standard textbook order
 * @c |arg1,arg2> (and @c |c1,c2,target> for 3-qubit gates), where the first
 * argument is the most significant bit of the matrix basis index.
 * When OpenCL is enabled, it also manages the device memory and synchronization state.
 */
typedef struct Qc2Register {
    int n_qubits;       /**< Number of qubits in the register */
    size_t dim;         /**< Dimension of the state vector (2^n_qubits) */
    qc2_complex *amplitudes; /**< Array of complex amplitudes on the Host */
#if defined(QC2_USE_OPENCL)
    cl_mem device_amplitudes; /**< Array of amplitudes on the Device (OpenCL) */
    int device_dirty;   /**< Flag indicating if device memory has newer data than host */
#endif
} Qc2Register;

/**
 * @brief 2x2 unitary matrix representing a single-qubit quantum gate.
 *
 * Uses plain real/imaginary @c qc2_float fields so the struct layout and ABI
 * are identical across ISO C11, C++17, MSVC, and cross-language LTO builds.
 */
typedef struct Qc2Gate1Q {
    qc2_float u00_re; /**< Real part of matrix element (0,0). */
    qc2_float u00_im; /**< Imaginary part of matrix element (0,0). */
    qc2_float u01_re; /**< Real part of matrix element (0,1). */
    qc2_float u01_im; /**< Imaginary part of matrix element (0,1). */
    qc2_float u10_re; /**< Real part of matrix element (1,0). */
    qc2_float u10_im; /**< Imaginary part of matrix element (1,0). */
    qc2_float u11_re; /**< Real part of matrix element (1,1). */
    qc2_float u11_im; /**< Imaginary part of matrix element (1,1). */
} Qc2Gate1Q;

/**
 * @brief Constructs a Qc2Gate1Q from four complex matrix elements.
 *
 * @param u00 Matrix element (0,0).
 * @param u01 Matrix element (0,1).
 * @param u10 Matrix element (1,0).
 * @param u11 Matrix element (1,1).
 * @return Initialized Qc2Gate1Q value.
 */
static inline Qc2Gate1Q qc2_gate1q(qc2_complex u00, qc2_complex u01, qc2_complex u10, qc2_complex u11) {
    Qc2Gate1Q g;
    g.u00_re = QC2_CREAL(u00); g.u00_im = QC2_CIMAG(u00);
    g.u01_re = QC2_CREAL(u01); g.u01_im = QC2_CIMAG(u01);
    g.u10_re = QC2_CREAL(u10); g.u10_im = QC2_CIMAG(u10);
    g.u11_re = QC2_CREAL(u11); g.u11_im = QC2_CIMAG(u11);
    return g;
}

#if defined(_WIN32) || defined(__CYGWIN__)
    #if defined(QC2_BUILDING_DLL)
        #define QC2_API __declspec(dllexport)
    #elif defined(QC2_SHARED)
        #define QC2_API __declspec(dllimport)
    #else
        #define QC2_API
    #endif
#elif defined(__GNUC__) && __GNUC__ >= 4
    #define QC2_API __attribute__((visibility("default")))
#else
    #define QC2_API
#endif

#if defined(__cplusplus)
extern "C" {
#endif

/**
 * @brief Seeds the random number generator.
 *
 * @param seed The seed value.
 */
QC2_API void qc2_seed(unsigned int seed);

/**
 * @brief Initializes the QC2 library.
 *
 * Ideally called once at the start of the program.
 * Initializes internal tables (trig tables) and OpenCL context if enabled.
 *
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_init(void);

/**
 * @brief Cleans up resources used by the QC2 library.
 *
 * Frees internal tables and OpenCL context.
 */
QC2_API void qc2_destroy(void);

/**
 * @brief Creates a new quantum register.
 *
 * Allocates memory for the state vector and initializes it to |0...0>.
 *
 * @param n_qubits Number of qubits in the register.
 * @return Pointer to the new Qc2Register, or NULL on failure.
 */
QC2_API Qc2Register* qc2_create_register(int n_qubits);

/**
 * @brief Destroys a quantum register.
 *
 * Frees the associated memory on host and device.
 *
 * @param reg Pointer to the Qc2Register to destroy.
 */
QC2_API void qc2_destroy_register(Qc2Register *reg);

/**
 * @brief Resets the quantum register to the state |0...0>.
 *
 * @param reg Pointer to the Qc2Register.
 */
QC2_API void qc2_reset(Qc2Register *reg);

/**
 * @brief Synchronizes device amplitudes to host memory if the GPU buffer is dirty.
 *
 * When compiled with OpenCL support, call this before reading
 * @c reg->amplitudes directly on the host. Without OpenCL this is a no-op.
 *
 * @param reg Pointer to the Qc2Register.
 */
QC2_API void qc2_sync_host(Qc2Register *reg);

/**
 * @brief Prints the current state vector to stdout.
 *
 * Only prints non-zero amplitudes (above QC2_PRINT_THRESHOLD).
 *
 * @param reg Pointer to the Qc2Register.
 */
QC2_API void qc2_print_state(Qc2Register *reg);

// Gates

/**
 * @brief Fuses two consecutive single-qubit gates into one 2x2 matrix.
 *
 * Returns the matrix product @c second * first (circuit application order:
 * @p first is applied to the state before @p second ).
 *
 * @param first First single-qubit gate to apply.
 * @param second Second single-qubit gate to apply.
 * @return Combined 2x2 gate matrix.
 */
QC2_API Qc2Gate1Q qc2_fuse_1q(Qc2Gate1Q first, Qc2Gate1Q second);

/**
 * @brief Applies an arbitrary single-qubit 2x2 unitary matrix to a target qubit.
 *
 * Rejects matrices containing NaN or Inf components.
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @param gate Single-qubit 2x2 unitary matrix.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_apply_1q_matrix(Qc2Register *reg, int target_qubit, Qc2Gate1Q gate);

/**
 * @brief Fuses a sequence of single-qubit gates on the same qubit and applies them in one pass.
 *
 * Gates are multiplied in circuit order: @c gates[0] is applied first and
 * @c gates[count-1] last.
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @param gates Array of single-qubit gates.
 * @param count Number of gates in @p gates (must be >= 1).
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_apply_fused_1q_sequence(Qc2Register *reg, int target_qubit, const Qc2Gate1Q *gates, size_t count);

/**
 * @brief Applies an arbitrary controlled single-qubit 2x2 unitary matrix.
 *
 * Applies @p gate to @p target when @p control is |1>. Rejects matrices
 * containing NaN or Inf components and invalid/equal qubit indices.
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @param gate Single-qubit 2x2 unitary matrix.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_apply_controlled_1q_matrix(Qc2Register *reg, int control, int target, Qc2Gate1Q gate);

/**
 * @brief Applies the Pauli-X gate (NOT) to a target qubit.
 *
 * Matrix:
 * │ 0  1 │
 * │ 1  0 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_pauli_x(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Pauli-Y gate to a target qubit.
 *
 * Matrix:
 * │ 0  -i │
 * │ i   0 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_pauli_y(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Pauli-Z gate to a target qubit.
 *
 * Matrix:
 * │ 1   0 │
 * │ 0  -1 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_pauli_z(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Hadamard gate to a target qubit.
 *
 * Creates superposition.
 * Matrix:
 * │ 1/√2   1/√2 │
 * │ 1/√2  -1/√2 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_hadamard(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Phase gate (S gate) to a target qubit.
 *
 * Rotates phase by PI/2 around Z axis.
 * Matrix:
 * │ 1  0 │
 * │ 0  i │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_phase(Qc2Register *reg, int target_qubit); // S gate

/**
 * @brief Applies the T gate to a target qubit.
 *
 * Rotates phase by PI/4 around Z axis.
 * Matrix:
 * │ 1      0    │
 * │ 0  e^(iπ/4) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_t_gate(Qc2Register *reg, int target_qubit); // T gate

// Rotation Gates

/**
 * @brief Applies a rotation around the X axis.
 *
 * Matrix:
 * │   cos(θ/2)   -i·sin(θ/2) │
 * │ -i·sin(θ/2)    cos(θ/2)  │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @param theta Rotation angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_rx(Qc2Register *reg, int target_qubit, qc2_float theta);

/**
 * @brief Applies a rotation around the Y axis.
 *
 * Matrix:
 * │ cos(θ/2)  -sin(θ/2) │
 * │ sin(θ/2)   cos(θ/2) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @param theta Rotation angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_ry(Qc2Register *reg, int target_qubit, qc2_float theta);

/**
 * @brief Applies a rotation around the Z axis.
 *
 * Matrix:
 * │ e^(-iθ/2)      0    │
 * │     0      e^(iθ/2) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @param theta Rotation angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_rz(Qc2Register *reg, int target_qubit, qc2_float theta);

// Generic Gate

/**
 * @brief Applies a universal single-qubit rotation gate U3.
 *
 * Matrix:
 * │    cos(θ/2)        -e^(iλ)·sin(θ/2)  │
 * │ e^(iφ)·sin(θ/2)  e^(i(φ+λ))·cos(θ/2) │
 *
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @param theta Rotation angle in radians.
 * @param phi Phase parameter in radians.
 * @param lambda Phase parameter in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_u3(Qc2Register *reg, int target_qubit, qc2_float theta, qc2_float phi, qc2_float lambda);

// Two Qubit Gates
// Note on bit-ordering: state vector indices are little-endian (bit k = 1 << k).
// Multi-qubit gate matrices in this documentation use standard textbook order
// |arg1, arg2> (and |c1, c2, target> for 3-qubit gates), where the first argument
// is the most significant bit of the matrix basis index.

/**
 * @brief Applies the Controlled-NOT (CNOT) gate.
 *
 * Flips the target qubit if the control qubit is |1>.
 * Matrix:
 * │ 1  0  0  0 │
 * │ 0  1  0  0 │
 * │ 0  0  0  1 │
 * │ 0  0  1  0 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cnot(Qc2Register *reg, int control, int target);

/**
 * @brief Applies the Controlled-Y gate.
 *
 * Applies Y to target if control is |1>.
 * Matrix:
 * │ 1  0  0   0 │
 * │ 0  1  0   0 │
 * │ 0  0  0  -i │
 * │ 0  0  i   0 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cy(Qc2Register *reg, int control, int target);

/**
 * @brief Applies the Controlled-Z gate.
 *
 * Applies Z to target if control is |1>. Equivalent to phase flip if both are |1>.
 * Matrix:
 * │ 1  0  0  0 │
 * │ 0  1  0  0 │
 * │ 0  0  1  0 │
 * │ 0  0  0 -1 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cz(Qc2Register *reg, int control, int target);

/**
 * @brief Applies the Controlled-Phase gate.
 *
 * Applies Phase(theta) to target if control is |1>.
 * Matrix:
 * │ 1  0  0    0    │
 * │ 0  1  0    0    │
 * │ 0  0  1    0    │
 * │ 0  0  0  e^(iθ) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @param theta Phase angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cp(Qc2Register *reg, int control, int target, qc2_float theta);

/**
 * @brief Swaps the states of two qubits.
 *
 * Matrix:
 * │ 1  0  0  0 │
 * │ 0  0  1  0 │
 * │ 0  1  0  0 │
 * │ 0  0  0  1 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param qubit1 Index of the first qubit.
 * @param qubit2 Index of the second qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_swap(Qc2Register *reg, int qubit1, int qubit2);

// Three Qubit Gates

/**
 * @brief Applies the Toffoli gate (CCNOT).
 *
 * Flips the target qubit if both control qubits are |1>.
 * Matrix (8x8):
 * │ 1  0  0  0  0  0  0  0 │
 * │ 0  1  0  0  0  0  0  0 │
 * │ 0  0  1  0  0  0  0  0 │
 * │ 0  0  0  1  0  0  0  0 │
 * │ 0  0  0  0  1  0  0  0 │
 * │ 0  0  0  0  0  1  0  0 │
 * │ 0  0  0  0  0  0  0  1 │
 * │ 0  0  0  0  0  0  1  0 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control1 Index of the first control qubit.
 * @param control2 Index of the second control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_ccnot(Qc2Register *reg, int control1, int control2, int target); // Toffoli

// Measurement

/**
 * @brief Measures a specific qubit, collapsing the state vector.
 *
 * The state becomes consistent with the measurement result.
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the qubit to measure.
 * @return The result of the measurement (0 or 1), or -1 on invalid input.
 */
QC2_API int qc2_measure(Qc2Register *reg, int target_qubit);

// Utilities

/**
 * @brief Calculates the probability of measuring 0 for a qubit.
 *
 * Does NOT collapse the state vector.
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the qubit.
 * @return Probability [0.0, 1.0], or 0.0 on invalid input.
 */
QC2_API qc2_float qc2_get_prob_zero(const Qc2Register *reg, int target_qubit);

/**
 * @brief Calculates the probability of measuring 1 for a qubit.
 *
 * Does NOT collapse the state vector.
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the qubit.
 * @return Probability [0.0, 1.0], or 0.0 on invalid input.
 */
QC2_API qc2_float qc2_get_prob_one(const Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Identity gate (I) to a target qubit.
 *
 * Matrix:
 * │ 1  0 │
 * │ 0  1 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_identity(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Square-Root of X gate (√X) to a target qubit.
 *
 * Also known as sqrt(NOT). Creates a superposition between |0> and |1>
 * with a relative phase.
 * Matrix:
 * │ (1+i)/2  (1-i)/2 │
 * │ (1-i)/2  (1+i)/2 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_sqrt_x(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Square-Root of Y gate (√Y) to a target qubit.
 *
 * Satisfies (√Y)^2 = Y and equals exp(iπ/4) * RY(π/2).
 * Matrix:
 * │ (1+i)/2  -(1+i)/2 │
 * │ (1+i)/2   (1+i)/2 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_sqrt_y(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Square-Root of Z gate (√Z) to a target qubit.
 *
 * Alias wrapper delegating to qc2_phase() (S gate), since S^2 = Z.
 * Matrix:
 * │ 1  0 │
 * │ 0  i │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_sqrt_z(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the U1 gate (phase rotation) to a target qubit.
 *
 * Also known as Rz(λ) up to a global phase.
 * Matrix:
 * │ 1     0   │
 * │ 0  e^(iλ) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @param lambda Phase angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_u1(Qc2Register *reg, int target_qubit, qc2_float lambda);

/**
 * @brief Applies the U2 gate to a target qubit.
 *
 * Matrix:
 * │   1/√2         -e^(iλ)/√2  │
 * │ e^(iφ)/√2    e^(i(φ+λ))/√2 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @param phi Phase parameter in radians.
 * @param lambda Phase parameter in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_u2(Qc2Register *reg, int target_qubit, qc2_float phi, qc2_float lambda);

/**
 * @brief Applies the Phase gate (P) to a target qubit.
 *
 * Alias wrapper delegating to qc2_phase() (fixed π/2 phase gate S,
 * distinct from parametric qc2_u1() and qc2_cp()). Equivalent to T^2.
 * Matrix:
 * │ 1  0 │
 * │ 0  i │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_p(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Phase dagger gate (P†) to a target qubit.
 *
 * Inverse of Phase gate. Rotates phase by -π/2 around Z axis.
 * Matrix:
 * │ 1   0 │
 * │ 0  -i │
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_p_dagger(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Hadamard gate to a row of qubits.
 *
 * Applies H to all qubits from first_qubit to first_qubit+num_qubits-1.
 * Useful for creating uniform superposition states.
 *
 * @param reg Pointer to the Qc2Register.
 * @param first_qubit First qubit index.
 * @param num_qubits Number of qubits to apply Hadamard.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_hadamard_row(Qc2Register *reg, int first_qubit, int num_qubits);

/**
 * @brief Applies the Walsh-Hadamard transform.
 *
 * Applies Hadamard to ALL qubits in the register.
 * Creates the uniform superposition state |+...+>.
 *
 * @param reg Pointer to the Qc2Register.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_walsh(Qc2Register *reg);

/**
 * @brief Applies the Controlled-Hadamard (CH) gate.
 *
 * Applies Hadamard to target if control is |1>.
 * Matrix:
 * │ 1    0    0      0  │
 * │ 0    1    0      0  │
 * │ 0    0  1/√2   1/√2 │
 * │ 0    0  1/√2  -1/√2 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_ch(Qc2Register *reg, int control, int target);

/**
 * @brief Applies the Controlled-Phase (CS) gate.
 *
 * Applies S gate to target if control is |1>.
 * Matrix:
 * │ 1  0  0  0 │
 * │ 0  1  0  0 │
 * │ 0  0  1  0 │
 * │ 0  0  0  i │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cs(Qc2Register *reg, int control, int target);

/**
 * @brief Applies the Controlled-T (CT) gate.
 *
 * Applies T gate to target if control is |1>.
 * Matrix:
 * │ 1  0  0      0    │
 * │ 0  1  0      0    │
 * │ 0  0  1      0    │
 * │ 0  0  0  e^(iπ/4) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_ct(Qc2Register *reg, int control, int target);

/**
 * @brief Applies the Controlled-RX (CRX) gate.
 *
 * Applies RX(theta) to target if control is |1>.
 * Matrix:
 * │ 1  0       0           0      │
 * │ 0  1       0           0      │
 * │ 0  0    cos(θ/2)  -i·sin(θ/2) │
 * │ 0  0  -i·sin(θ/2)   cos(θ/2)  │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @param theta Rotation angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_crx(Qc2Register *reg, int control, int target, qc2_float theta);

/**
 * @brief Applies the Controlled-RY (CRY) gate.
 *
 * Applies RY(theta) to target if control is |1>.
 * Matrix:
 * │ 1  0     0          0     │
 * │ 0  1     0          0     │
 * │ 0  0  cos(θ/2)  -sin(θ/2) │
 * │ 0  0  sin(θ/2)   cos(θ/2) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @param theta Rotation angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cry(Qc2Register *reg, int control, int target, qc2_float theta);

/**
 * @brief Applies the Controlled-RZ (CRZ) gate.
 *
 * Applies RZ(theta) to target if control is |1>.
 * Matrix:
 * │ 1  0      0          0    │
 * │ 0  1      0          0    │
 * │ 0  0  e^(-iθ/2)      0    │
 * │ 0  0      0      e^(iθ/2) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @param theta Rotation angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_crz(Qc2Register *reg, int control, int target, qc2_float theta);

/**
 * @brief Applies the Controlled-U1 (CU1) gate.
 *
 * Alias wrapper delegating to qc2_cp(). Applies U1(lambda) to target if control is |1>.
 * Matrix:
 * │ 1  0  0    0    │
 * │ 0  1  0    0    │
 * │ 0  0  1    0    │
 * │ 0  0  0  e^(iλ) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @param lambda Phase angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cu1(Qc2Register *reg, int control, int target, qc2_float lambda);

/**
 * @brief Applies the general 4-parameter Controlled-U (CU) gate.
 *
 * Applies exp(i*gamma) * U3(theta, phi, lambda) to target if control is |1>.
 * Including gamma is required for universality over controlled single-qubit
 * unitaries, since global phase on the target becomes an observable relative
 * phase on the control qubit.
 * Matrix:
 * │ 1  0          0                        0               │
 * │ 0  1          0                        0               │
 * │ 0  0   e^(iγ)·cos(θ/2)        -e^(i(γ+λ))·sin(θ/2)     │
 * │ 0  0   e^(i(γ+φ))·sin(θ/2)   e^(i(γ+φ+λ))·cos(θ/2)     │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @param theta Rotation angle in radians.
 * @param phi Phase parameter in radians.
 * @param lambda Phase parameter in radians.
 * @param gamma Global phase parameter on the controlled block, in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cu(Qc2Register *reg, int control, int target,
                   qc2_float theta, qc2_float phi, qc2_float lambda, qc2_float gamma);

/**
 * @brief Applies the Controlled-U2 (CU2) gate.
 *
 * Alias wrapper delegating to qc2_cu(reg, control, target, QC2_PI_HALF, phi, lambda, QC2_0_0).
 * Matrix:
 * │ 1  0      0              0        │
 * │ 0  1      0              0        │
 * │ 0  0    1/√2        -e^(iλ)/√2    │
 * │ 0  0  e^(iφ)/√2   e^(i(φ+λ))/√2   │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @param phi Phase parameter in radians.
 * @param lambda Phase parameter in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cu2(Qc2Register *reg, int control, int target, qc2_float phi, qc2_float lambda);

/**
 * @brief Applies the Controlled-U3 (CU3) gate.
 *
 * Alias wrapper delegating to qc2_cu(reg, control, target, theta, phi, lambda, QC2_0_0).
 * Matrix:
 * │ 1  0        0                       0            │
 * │ 0  1        0                       0            │
 * │ 0  0     cos(θ/2)         -e^(iλ)·sin(θ/2)       │
 * │ 0  0   e^(iφ)·sin(θ/2)   e^(i(φ+λ))·cos(θ/2)     │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @param theta Rotation angle in radians.
 * @param phi Phase parameter in radians.
 * @param lambda Phase parameter in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cu3(Qc2Register *reg, int control, int target,
                    qc2_float theta, qc2_float phi, qc2_float lambda);

/**
 * @brief Applies the iSWAP gate.
 *
 * Swaps qubits with a phase factor of i.
 * Matrix:
 * │ 1  0  0  0 │
 * │ 0  0  i  0 │
 * │ 0  i  0  0 │
 * │ 0  0  0  1 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param qubit1 Index of the first qubit.
 * @param qubit2 Index of the second qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_iswap(Qc2Register *reg, int qubit1, int qubit2);

/**
 * @brief Applies the Square-Root of CNOT (√CNOT) gate.
 *
 * Also known as sqrt(CX). Useful for creating entangled states
 * from product states.
 * Matrix:
 * │ 1  0     0        0    │
 * │ 0  1     0        0    │
 * │ 0  0  (1+i)/2  (1-i)/2 │
 * │ 0  0  (1-i)/2  (1+i)/2 │
 *
 * (Decomposition: √CNOT = (I ⊗ H) · CS · (I ⊗ H))
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_sqrt_cnot(Qc2Register *reg, int control, int target);

/**
 * @brief Applies the RXX gate (rotation around XX axis).
 *
 * Implements exp(-i*theta/2 * X⊗X).
 * Matrix:
 * │   cos(θ/2)        0            0       -i·sin(θ/2) │
 * │      0         cos(θ/2)   -i·sin(θ/2)       0      │
 * │      0        -i·sin(θ/2)   cos(θ/2)        0      │
 * │ -i·sin(θ/2)       0            0         cos(θ/2)  │
 *
 * @param reg Pointer to the Qc2Register.
 * @param qubit1 Index of the first qubit.
 * @param qubit2 Index of the second qubit.
 * @param theta Rotation angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_rxx(Qc2Register *reg, int qubit1, int qubit2, qc2_float theta);

/**
 * @brief Applies the RYY gate (rotation around YY axis).
 *
 * Implements exp(-i*theta/2 * Y⊗Y).
 * Matrix:
 * │  cos(θ/2)       0           0        i·sin(θ/2) │
 * │    0         cos(θ/2)   -i·sin(θ/2)       0     │
 * │    0        -i·sin(θ/2)   cos(θ/2)        0     │
 * │ i·sin(θ/2)      0           0         cos(θ/2)  │
 *
 * @param reg Pointer to the Qc2Register.
 * @param qubit1 Index of the first qubit.
 * @param qubit2 Index of the second qubit.
 * @param theta Rotation angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_ryy(Qc2Register *reg, int qubit1, int qubit2, qc2_float theta);

/**
 * @brief Applies the RZZ gate (rotation around ZZ axis).
 *
 * Implements exp(-i*theta/2 * Z⊗Z).
 * Matrix:
 * │ e^(-iθ/2)    0        0         0     │
 * │    0      e^(iθ/2)    0         0     │
 * │    0         0     e^(iθ/2)     0     │
 * │    0         0        0     e^(-iθ/2) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param qubit1 Index of the first qubit.
 * @param qubit2 Index of the second qubit.
 * @param theta Rotation angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_rzz(Qc2Register *reg, int qubit1, int qubit2, qc2_float theta);

/**
 * @brief Applies the ECR (echoed RZX) gate.
 *
 * Equivalent to RZX(π/2) up to single-qubit rotations.
 * Matrix:
 * │      0           0      1/√2   i/√2 │
 * │      0           0      i/√2   1/√2 │
 * │    1/√2      -i/√2         0      0 │
 * │   -i/√2       1/√2         0      0 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param qubit1 Index of the first qubit.
 * @param qubit2 Index of the second qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_ecr(Qc2Register *reg, int qubit1, int qubit2);

/**
 * @brief Applies CZ equivalent gate.
 *
 * Alias wrapper delegating to qc2_cz().
 * Matrix:
 * │ 1  0  0  0 │
 * │ 0  1  0  0 │
 * │ 0  0  1  0 │
 * │ 0  0  0 -1 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cz_equiv(Qc2Register *reg, int control, int target);

/**
 * @brief Applies the Fredkin gate (CSWAP).
 *
 * Swaps target1 and target2 if control is |1>.
 * Matrix (8x8):
 * │ 1  0  0  0  0  0  0  0 │
 * │ 0  1  0  0  0  0  0  0 │
 * │ 0  0  1  0  0  0  0  0 │
 * │ 0  0  0  1  0  0  0  0 │
 * │ 0  0  0  0  1  0  0  0 │
 * │ 0  0  0  0  0  0  1  0 │
 * │ 0  0  0  0  0  1  0  0 │
 * │ 0  0  0  0  0  0  0  1 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target1 Index of the first target qubit.
 * @param target2 Index of the second target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_fredkin(Qc2Register *reg, int control, int target1, int target2);

/**
 * @brief Applies the Controlled-Controlled-Hadamard (CCH) gate.
 *
 * Applies Hadamard to target if both controls are |1>.
 * Matrix (8x8):
 * │ 1  0  0  0  0  0    0    0   │
 * │ 0  1  0  0  0  0    0    0   │
 * │ 0  0  1  0  0  0    0    0   │
 * │ 0  0  0  1  0  0    0    0   │
 * │ 0  0  0  0  1  0    0    0   │
 * │ 0  0  0  0  0  1    0    0   │
 * │ 0  0  0  0  0  0  1/√2  1/√2 │
 * │ 0  0  0  0  0  0  1/√2 -1/√2 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control1 Index of the first control qubit.
 * @param control2 Index of the second control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cch(Qc2Register *reg, int control1, int control2, int target);

/**
 * @brief Applies the Controlled-Controlled-Z (CCZ) gate.
 *
 * Applies Z to target if both controls are |1>.
 * Applies a phase of -1 to the |111> state.
 * Matrix (8x8):
 * │ 1  0  0  0  0  0  0  0 │
 * │ 0  1  0  0  0  0  0  0 │
 * │ 0  0  1  0  0  0  0  0 │
 * │ 0  0  0  1  0  0  0  0 │
 * │ 0  0  0  0  1  0  0  0 │
 * │ 0  0  0  0  0  1  0  0 │
 * │ 0  0  0  0  0  0  1  0 │
 * │ 0  0  0  0  0  0  0 -1 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control1 Index of the first control qubit.
 * @param control2 Index of the second control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_ccz(Qc2Register *reg, int control1, int control2, int target);

/**
 * @brief Applies the Controlled-Controlled-Phase (CCP) gate.
 *
 * Applies phase exp(i*theta) to target if both controls are |1>.
 * Matrix (8x8):
 * │ 1  0  0  0  0  0  0   0    │
 * │ 0  1  0  0  0  0  0   0    │
 * │ 0  0  1  0  0  0  0   0    │
 * │ 0  0  0  1  0  0  0   0    │
 * │ 0  0  0  0  1  0  0   0    │
 * │ 0  0  0  0  0  1  0   0    │
 * │ 0  0  0  0  0  0  1   0    │
 * │ 0  0  0  0  0  0  0 e^(iθ) │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control1 Index of the first control qubit.
 * @param control2 Index of the second control qubit.
 * @param target Index of the target qubit.
 * @param theta Phase angle in radians.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_ccp(Qc2Register *reg, int control1, int control2, int target, qc2_float theta);

/**
 * @brief Applies the Toffoli gate.
 *
 * Alias wrapper delegating to qc2_ccnot(). Flips the target qubit if both control qubits are |1>.
 * Matrix (8x8):
 * │ 1  0  0  0  0  0  0  0 │
 * │ 0  1  0  0  0  0  0  0 │
 * │ 0  0  1  0  0  0  0  0 │
 * │ 0  0  0  1  0  0  0  0 │
 * │ 0  0  0  0  1  0  0  0 │
 * │ 0  0  0  0  0  1  0  0 │
 * │ 0  0  0  0  0  0  0  1 │
 * │ 0  0  0  0  0  0  1  0 │
 *
 * @param reg Pointer to the Qc2Register.
 * @param control1 Index of the first control qubit.
 * @param control2 Index of the second control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_toffoli(Qc2Register *reg, int control1, int control2, int target);

// Gate Alias Wrappers

/**
 * @brief Applies the Identity gate (I) to a target qubit.
 *
 * Alias wrapper delegating to qc2_identity().
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_i(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Square-Root of X gate (√X) to a target qubit.
 *
 * Alias wrapper delegating to qc2_sqrt_x().
 *
 * @param reg Pointer to the Qc2Register.
 * @param target_qubit Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_swap_not(Qc2Register *reg, int target_qubit);

/**
 * @brief Applies the Square-Root of CNOT (√CNOT) gate.
 *
 * Alias wrapper delegating to qc2_sqrt_cnot().
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_sqrt_cx(Qc2Register *reg, int control, int target);

/**
 * @brief Applies the Fredkin gate (CSWAP).
 *
 * Alias wrapper delegating to qc2_fredkin().
 *
 * @param reg Pointer to the Qc2Register.
 * @param control Index of the control qubit.
 * @param target1 Index of the first target qubit.
 * @param target2 Index of the second target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_cswap(Qc2Register *reg, int control, int target1, int target2);

/**
 * @brief Applies the Toffoli gate (CCNOT).
 *
 * Alias wrapper delegating directly to qc2_ccnot().
 *
 * @param reg Pointer to the Qc2Register.
 * @param control1 Index of the first control qubit.
 * @param control2 Index of the second control qubit.
 * @param target Index of the target qubit.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_toffoli_gate(Qc2Register *reg, int control1, int control2, int target);

// Advanced Measurements

/**
 * @brief Measures multiple qubits.
 *
 * Collapses the state vector for all specified qubits.
 *
 * @param reg Pointer to the Qc2Register.
 * @param qubits Array of qubit indices to measure.
 * @param num_qubits Number of qubits to measure.
 * @return Pointer to array of measurement results (0 or 1), or NULL on failure.
 *         Caller is responsible for freeing the returned array.
 */
QC2_API int* qc2_measure_multiple(Qc2Register *reg, const int *qubits, int num_qubits);

/**
 * @brief Gets probabilities for multiple qubits without collapsing.
 *
 * Returns the probability of measuring 0 for each specified qubit.
 *
 * @param reg Pointer to the Qc2Register.
 * @param qubits Array of qubit indices.
 * @param num_qubits Number of qubits.
 * @return Pointer to array of probabilities, or NULL on failure.
 *         Caller is responsible for freeing the returned array.
 */
QC2_API qc2_float* qc2_measure_partial(const Qc2Register *reg, const int *qubits, int num_qubits);

/**
 * @brief Measures a qubit in an arbitrary basis.
 *
 * Measures in basis X, Y, or Z.
 * Basis: 0=X, 1=Y, 2=Z.
 * When measuring in basis X or Y, the target qubit is rotated into the
 * computational (Z) basis before collapsing the state vector.
 *
 * @param reg Pointer to the Qc2Register.
 * @param qubit Index of the qubit to measure.
 * @param basis Basis to measure in (0=X, 1=Y, 2=Z).
 * @return Measurement result (0 or 1), or -1 on invalid input/basis.
 */
QC2_API int qc2_measure_basis(Qc2Register *reg, int qubit, int basis);

// Utilities

/**
 * @brief Normalizes the quantum register state vector.
 *
 * Ensures the state vector has unit norm.
 *
 * @param reg Pointer to the Qc2Register.
 * @return 1 on success, 0 on failure.
 */
QC2_API int qc2_normalize(Qc2Register *reg);

/**
 * @brief Calculates the fidelity between two quantum states.
 *
 * Fidelity F = |<ψ|φ>|^2 for pure states.
 *
 * @param reg1 Pointer to the first Qc2Register.
 * @param reg2 Pointer to the second Qc2Register.
 * @return Fidelity value [0.0, 1.0], or 0.0 on invalid/mismatched input.
 */
QC2_API qc2_float qc2_fidelity(const Qc2Register *reg1, const Qc2Register *reg2);

/**
 * @brief Computes the partial trace of a quantum register.
 *
 * Traces out specified qubits to get reduced density matrix probabilities.
 *
 * @param reg Pointer to the Qc2Register.
 * @param qubits_to_trace Array of qubit indices to trace out.
 * @param num_qubits Number of qubits to trace out.
 * @param remaining_qubits Input array of qubit indices to keep in the reduced state.
 * @param num_remaining Number of remaining qubits.
 * @return Pointer to array of probabilities for each basis state of remaining qubits, or NULL on failure.
 *         Caller is responsible for freeing the returned array.
 */
QC2_API qc2_float* qc2_partial_trace(const Qc2Register *reg, const int *qubits_to_trace, 
                        int num_qubits, const int *remaining_qubits, int num_remaining);

/**
 * @brief Creates a copy of a quantum register.
 *
 * @param reg Pointer to the Qc2Register to copy.
 * @return Pointer to new Qc2Register, or NULL on failure.
 */
QC2_API Qc2Register* qc2_copy(const Qc2Register *reg);

#if defined(__cplusplus)
}
#endif

#endif // QC2_H
