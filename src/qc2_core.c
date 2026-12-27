// QC2
// This library is free software; you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
// This library is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
// You should have received a copy of the GNU Lesser General Public License along with this library; if not, see <https://www.gnu.org/licenses/>.
#include "qc2_internal.h"
#include <float.h>

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_ATOMICS__) && !defined(_MSC_VER)
#include <stdatomic.h>
static atomic_flag qc2_init_lock = ATOMIC_FLAG_INIT;
static void qc2_lock(void) {
    while (atomic_flag_test_and_set_explicit(&qc2_init_lock, memory_order_acquire)) {}
}
static void qc2_unlock(void) {
    atomic_flag_clear_explicit(&qc2_init_lock, memory_order_release);
}
#elif defined(_MSC_VER)
#include <intrin.h>
static volatile long qc2_init_lock = 0;
static void qc2_lock(void) {
    while (_InterlockedExchange(&qc2_init_lock, 1) != 0) {}
}
static void qc2_unlock(void) {
    _InterlockedExchange(&qc2_init_lock, 0);
}
#else
static void qc2_lock(void) {}
static void qc2_unlock(void) {}
#endif
static int qc2_initialized = 0;

#if defined(_MSC_VER)
#define QC2_THREAD_LOCAL __declspec(thread)
#else
#define QC2_THREAD_LOCAL _Thread_local
#endif

// Type used for random number generation
typedef uint64_t qc2_rng_u64;

// -- Randomness --
static uint64_t qc2_rng_thread_seq = 0;
static QC2_THREAD_LOCAL qc2_rng_u64 qc2_rng_state = 88172645463325252ULL; // Default non-zero seed (Thread Local)
static QC2_THREAD_LOCAL int qc2_rng_seeded = 0;

// Xorshift64 implementation
static qc2_rng_u64 qc2_xorshift64(void) {
    qc2_rng_u64 x = qc2_rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    return qc2_rng_state = x;
}

static void qc2_ensure_rng_seeded(void) {
    if (qc2_rng_seeded) return;
    qc2_lock();
    uint64_t seq = ++qc2_rng_thread_seq;
    qc2_unlock();
    uint64_t z = ((uint64_t)time(NULL) ^ (uint64_t)(uintptr_t)&qc2_rng_state) +
                 (seq * 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    if (z == 0) z = 123456789ULL;
    qc2_rng_state = z;
    qc2_rng_seeded = 1;
    qc2_xorshift64();
}

// Generate qc2_float strictly in [0, 1)
static qc2_float qc2_rand_float(void) {
    qc2_ensure_rng_seeded();
    qc2_rng_u64 r = qc2_xorshift64();

    #if defined(QC2_USE_FLOAT)
    // 24 bits of mantissa: top 24 bits divided by 2^24 guarantees [0, 1)
    return (qc2_float)(r >> 40) * (1.0f / 16777216.0f);

    #elif defined(QC2_USE_DOUBLE)
    // 53 bits of mantissa: top 53 bits divided by 2^53 guarantees [0, 1)
    return (qc2_float)(r >> 11) * (1.0 / 9007199254740992.0);

    #elif defined(QC2_USE_LONG_DOUBLE)
        #if defined(LDBL_MANT_DIG) && LDBL_MANT_DIG >= 64
        // Extended precision (80-bit/128-bit): full 64 bits divided by 2^64
        return (qc2_float)r / 18446744073709551616.0L;
        #else
        // Fallback when long double is 64-bit IEEE-754 double
        return (qc2_float)(r >> 11) * (1.0L / 9007199254740992.0L);
        #endif
    #endif
}

void qc2_seed(unsigned int seed) {
    if (seed == 0) seed = 123456789u; // Xorshift cannot handle 0
    qc2_rng_state = (qc2_rng_u64)seed;
    qc2_rng_seeded = 1;
    // Warm up
    qc2_xorshift64();
}

// -- Memory Abstraction --

/**
 * @brief internal wrapper for aligned memory allocation.
 *
 * Uses C11 aligned_alloc on POSIX/standard C11 or _aligned_malloc on Windows.
 *
 * @param size bytes to allocate.
 * @return void* pointer to memory or NULL.
 */
static void* qc2_internal_malloc(size_t size) {
    if (size == 0) return NULL;
    #if defined(QC2_ALIGNED_MEMORY)
        #if defined(_WIN32)
        return _aligned_malloc(size, 64);
        #else
        if (size > SIZE_MAX - 63u) return NULL;
        size_t aligned_size = (size + 63u) & ~(size_t)63u;
        return aligned_alloc(64, aligned_size);
        #endif
    #else
    return malloc(size);
    #endif
}

/**
 * @brief Internal wrapper for freeing aligned memory.
 *
 * @param ptr Pointer to free.
 */
static void qc2_internal_free(void *ptr) {
    #if defined(QC2_ALIGNED_MEMORY) && defined(_WIN32)
    _aligned_free(ptr);
    #else
    free(ptr);
    #endif
}

// -- Trig Tables --
#if defined(QC2_USE_TRIG_TABLES)
static qc2_float *sin_table = NULL;

/**
 * @brief Initializes the pre-computed sine table with guard entry for linear interpolation.
 *
 * Allocated on heap to avoid large BSS capability.
 *
 * @return 1 on success, 0 on failure.
 */
static int qc2_internal_init_trig_tables(void) {
    if (sin_table) return 1;
    sin_table = qc2_internal_malloc((QC2_TRIG_TABLE_SIZE + 1) * sizeof(qc2_float));
    if (!sin_table) return 0;

    int i;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (i = 0; i < QC2_TRIG_TABLE_SIZE; i++) {
        qc2_float angle = (qc2_float)i * QC2_PI_DOUBLE / (qc2_float)QC2_TRIG_TABLE_SIZE;
        sin_table[i] = QC2_SIN(angle);
    }
    sin_table[QC2_TRIG_TABLE_SIZE] = QC2_0_0;
    return 1;
}

/**
 * @brief Frees the trig table.
 */
static void qc2_internal_cleanup_trig_tables(void) {
    if (sin_table) {
        qc2_internal_free(sin_table);
        sin_table = NULL;
    }
}

/**
 * @brief Fast sine lookup using linear interpolation.
 *
 * @param theta Angle in radians.
 * @return Interpolated sine value from table.
 */
qc2_float qc2_internal_fast_sin(qc2_float theta) {
    if (!sin_table || !isfinite(theta)) return QC2_SIN(theta);
    theta = QC2_FMOD(theta, QC2_PI_DOUBLE);
    if (theta < QC2_0_0) theta += QC2_PI_DOUBLE;
    qc2_float pos = theta * (qc2_float)QC2_TRIG_TABLE_SIZE / QC2_PI_DOUBLE;
    int index = (int)pos;
    if (index < 0 || index >= QC2_TRIG_TABLE_SIZE) {
        index = 0;
        pos = QC2_0_0;
    }
    qc2_float frac = pos - (qc2_float)index;
    return sin_table[index] + frac * (sin_table[index + 1] - sin_table[index]);
}

/**
 * @brief Fast cosine lookup using sine table with linear interpolation.
 *
 * cos(x) = sin(x + PI/2)
 *
 * @param theta Angle in radians.
 * @return Interpolated cosine value.
 */
qc2_float qc2_internal_fast_cos(qc2_float theta) {
    if (!sin_table || !isfinite(theta)) return QC2_COS(theta);
    theta = QC2_FMOD(theta, QC2_PI_DOUBLE);
    if (theta < QC2_0_0) theta += QC2_PI_DOUBLE;
    qc2_float pos = theta * (qc2_float)QC2_TRIG_TABLE_SIZE / QC2_PI_DOUBLE;
    int index = (int)pos;
    if (index < 0 || index >= QC2_TRIG_TABLE_SIZE) {
        index = 0;
        pos = QC2_0_0;
    }
    qc2_float frac = pos - (qc2_float)index;
    // cos(x) = sin(x + pi/2)
    index += QC2_TRIG_TABLE_SIZE / 4;
    // Wrap around
    if (index >= QC2_TRIG_TABLE_SIZE) index -= QC2_TRIG_TABLE_SIZE;
    return sin_table[index] + frac * (sin_table[index + 1] - sin_table[index]);
}
#endif

// -- Init/Destroy --
int qc2_init(void) {
    qc2_ensure_rng_seeded();

    qc2_lock();
    if (qc2_initialized) {
        qc2_unlock();
        return 1;
    }

    #if defined(QC2_USE_TRIG_TABLES)
    if (!qc2_internal_init_trig_tables()) {
        qc2_unlock();
        return 0;
    }
    #endif

    #if defined(QC2_USE_OPENCL)
    if (!qc2_internal_init_opencl()) {
        #if defined(QC2_USE_TRIG_TABLES)
        qc2_internal_cleanup_trig_tables();
        #endif
        qc2_unlock();
        return 0;
    }
    #endif

    qc2_initialized = 1;
    qc2_unlock();
    return 1;
}

void qc2_destroy(void) {
    qc2_lock();
    #if defined(QC2_USE_TRIG_TABLES)
    qc2_internal_cleanup_trig_tables();
    #endif

    #if defined(QC2_USE_OPENCL)
    qc2_internal_cleanup_opencl();
    #endif
    qc2_initialized = 0;
    qc2_unlock();
}

// -- Register Management --
Qc2Register* qc2_create_register(int n_qubits) {
    if (n_qubits < 1 || n_qubits >= (int)(sizeof(size_t) * 8)) return NULL;

    size_t dim = (size_t)1 << n_qubits;
    if (dim > SIZE_MAX / sizeof(qc2_complex)) return NULL;

    Qc2Register *reg = qc2_internal_malloc(sizeof(Qc2Register));
    if (!reg) return NULL;

    reg->n_qubits = n_qubits;
    reg->dim = dim;

    reg->amplitudes = qc2_internal_malloc(reg->dim * sizeof(qc2_complex));
    if (!reg->amplitudes) {
        qc2_internal_free(reg);
        return NULL;
    }

    // Initialize state to |0...0>
    memset(reg->amplitudes, 0, reg->dim * sizeof(qc2_complex));
    reg->amplitudes[0] = qc2_cfrom_real(QC2_1_0);

    #if defined(QC2_USE_OPENCL)
    // Initialization of device buffer is complex (fill vs copy).
    // Let's call a helper: qc2_internal_opencl_init_register(reg);
    // For this refactor, I will declare `int qc2_internal_opencl_init_register(Qc2Register *reg)` in header.
    if (!qc2_internal_opencl_init_register(reg)) {
        // If opencl init fails, we might just fail entirely or fallback?
        // Original code returned NULL if buffer creation failed.
        qc2_internal_free(reg->amplitudes);
        qc2_internal_free(reg);
        return NULL;
    }
    #endif

    return reg;
}

void qc2_destroy_register(Qc2Register *reg) {
    if (!reg) return;

    if (reg->amplitudes) qc2_internal_free(reg->amplitudes);

    #if defined(QC2_USE_OPENCL)
    // Helper: qc2_internal_opencl_free_register(reg);
    qc2_internal_opencl_free_register(reg);
    #endif

    qc2_internal_free(reg);
}

void qc2_reset(Qc2Register *reg) {
    if (!reg) return;

    memset(reg->amplitudes, 0, reg->dim * sizeof(qc2_complex));
    reg->amplitudes[0] = qc2_cfrom_real(QC2_1_0);

    #if defined(QC2_USE_OPENCL)
    qc2_internal_opencl_reset_register(reg);
    #endif
}

void qc2_sync_host(Qc2Register *reg) {
    if (!reg) return;
    #if defined(QC2_USE_OPENCL)
    qc2_internal_sync_to_host(reg);
    #else
    (void)reg;
    #endif
}

void qc2_print_state(Qc2Register *reg) {
    if (!reg) return;
    #if defined(QC2_USE_OPENCL)
    qc2_internal_sync_to_host(reg);
    #endif
    printf("Quantum Register State (N=%d):\n", reg->n_qubits);

    for (size_t i = 0; i < reg->dim; i++) {
        qc2_complex amp = reg->amplitudes[i];
        if (QC2_CABS(amp) > QC2_PRINT_THRESHOLD) {
            printf("|%zu>: %.3" QC2_FMT " + %.3" QC2_FMT "i (prob: %.3" QC2_FMT ")\n",
                    i, QC2_CREAL(amp), QC2_CIMAG(amp), qc2_cnorm2(amp));
        }
    }
}

// -- Measurement --

static qc2_float get_prob_bit(const Qc2Register *reg, int target_qubit, int bit_val) {
    if (!reg || target_qubit < 0 || target_qubit >= reg->n_qubits) return QC2_0_0;
    #if defined(QC2_USE_OPENCL)
    if (reg->device_dirty) {
        qc2_float gpu_prob = QC2_0_0;
        if (qc2_internal_prob_bit_opencl(reg, target_qubit, bit_val, &gpu_prob)) {
            return gpu_prob;
        }
        qc2_internal_sync_to_host((Qc2Register*)reg);
    }
    #endif

    qc2_float prob = QC2_0_0;
    size_t bit = 1ULL << target_qubit;

    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel
    {
        qc2_float local_prob = QC2_0_0;
        long long omp_i;
        long long omp_n = (long long)reg->dim;
        #pragma omp for nowait
        for (omp_i = 0; omp_i < omp_n; omp_i++) {
            size_t i = (size_t)omp_i;
            int is_one = (i & bit) != 0;
            if (is_one == bit_val) {
                local_prob += qc2_cnorm2(reg->amplitudes[i]);
            }
        }
        #pragma omp critical
        prob += local_prob;
    }
    #else
    for (size_t i = 0; i < reg->dim; i++) {
        int is_one = (i & bit) != 0;
        if (is_one == bit_val) {
            prob += qc2_cnorm2(reg->amplitudes[i]);
        }
    }
    #endif
    return prob;
}

qc2_float qc2_get_prob_one(const Qc2Register *reg, int target_qubit) {
    return get_prob_bit(reg, target_qubit, 1);
}

qc2_float qc2_get_prob_zero(const Qc2Register *reg, int target_qubit) {
    return get_prob_bit(reg, target_qubit, 0);
}

int qc2_measure(Qc2Register *reg, int target_qubit) {
    if (!reg || target_qubit < 0 || target_qubit >= reg->n_qubits) return -1;
    #if defined(QC2_USE_OPENCL)
    if (reg->device_dirty) {
        qc2_float gpu_p0 = QC2_0_0;
        qc2_float gpu_p1 = QC2_0_0;
        if (qc2_internal_prob_bit_opencl(reg, target_qubit, 0, &gpu_p0) &&
            qc2_internal_prob_bit_opencl(reg, target_qubit, 1, &gpu_p1)) {
            qc2_float gpu_total = gpu_p0 + gpu_p1;
            if (gpu_total <= QC2_EPSILON) return -1;

            int gpu_result;
            if (gpu_p1 <= QC2_0_0) {
                gpu_result = 0;
            } else if (gpu_p0 <= QC2_0_0) {
                gpu_result = 1;
            } else {
                qc2_float prob1 = gpu_p1 / gpu_total;
                qc2_float r = qc2_rand_float();
                gpu_result = (r < prob1) ? 1 : 0;
            }

            qc2_float gpu_denom = (gpu_result == 1) ? gpu_p1 : gpu_p0;
            qc2_float gpu_norm = (gpu_denom > QC2_0_0) ? (QC2_1_0 / QC2_SQRT(gpu_denom)) : QC2_0_0;
            if (qc2_internal_collapse_measure_opencl(reg, target_qubit, gpu_result, gpu_norm)) {
                return gpu_result;
            }
        }
        qc2_internal_sync_to_host(reg);
    }
    #endif

    size_t bit = 1ULL << target_qubit;
    qc2_float p0 = QC2_0_0;
    qc2_float p1 = QC2_0_0;

    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel
    {
        qc2_float local_p0 = QC2_0_0;
        qc2_float local_p1 = QC2_0_0;
        long long omp_i;
        long long omp_n = (long long)reg->dim;
        #pragma omp for nowait
        for (omp_i = 0; omp_i < omp_n; omp_i++) {
            size_t i = (size_t)omp_i;
            qc2_float p = qc2_cnorm2(reg->amplitudes[i]);
            if ((i & bit) != 0) local_p1 += p;
            else                local_p0 += p;
        }
        #pragma omp critical
        {
            p0 += local_p0;
            p1 += local_p1;
        }
    }
    #else
    for (size_t i = 0; i < reg->dim; i++) {
        qc2_float p = qc2_cnorm2(reg->amplitudes[i]);
        if ((i & bit) != 0) p1 += p;
        else                p0 += p;
    }
    #endif

    qc2_float total = p0 + p1;
    if (total <= QC2_EPSILON) return -1;

    int result;
    if (p1 <= QC2_0_0) {
        result = 0;
    } else if (p0 <= QC2_0_0) {
        result = 1;
    } else {
        qc2_float prob1 = p1 / total;
        qc2_float r = qc2_rand_float();
        result = (r < prob1) ? 1 : 0;
    }

    qc2_float denom = (result == 1) ? p1 : p0;
    qc2_float norm_factor = (denom > QC2_0_0) ? (QC2_1_0 / QC2_SQRT(denom)) : QC2_0_0;

    long long omp_i;
    long long omp_n = (long long)reg->dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        int is_one = (i & bit) != 0;
        if (is_one == result) {
            reg->amplitudes[i] = qc2_cscale(reg->amplitudes[i], norm_factor);
        } else {
            reg->amplitudes[i] = qc2_cfrom_real(QC2_0_0);
        }
    }

    // Sync back to device
    #if defined(QC2_USE_OPENCL)
    qc2_internal_sync_to_device(reg);
    #endif

    return result;
}

int* qc2_measure_multiple(Qc2Register *reg, const int *qubits, int num_qubits) {
    if (!reg || !qubits || num_qubits < 1) return NULL;

    for (int i = 0; i < num_qubits; i++) {
        if (qubits[i] < 0 || qubits[i] >= reg->n_qubits) {
            return NULL;
        }
    }

    int *results = (int*)malloc((size_t)num_qubits * sizeof(int));
    if (!results) return NULL;

    for (int i = 0; i < num_qubits; i++) {
        results[i] = qc2_measure(reg, qubits[i]);
    }

    return results;
}

qc2_float* qc2_measure_partial(const Qc2Register *reg, const int *qubits, int num_qubits) {
    if (!reg || !qubits || num_qubits < 1) return NULL;

    qc2_float *probs = (qc2_float*)malloc((size_t)num_qubits * sizeof(qc2_float));
    if (!probs) return NULL;

    for (int i = 0; i < num_qubits; i++) {
        if (qubits[i] < 0 || qubits[i] >= reg->n_qubits) {
            free(probs);
            return NULL;
        }
        probs[i] = qc2_get_prob_zero(reg, qubits[i]);
    }

    return probs;
}

int qc2_measure_basis(Qc2Register *reg, int qubit, int basis) {
    if (!reg || qubit < 0 || qubit >= reg->n_qubits || basis < 0 || basis > 2) return -1;

    if (basis == 0) {
        qc2_hadamard(reg, qubit);
    } else if (basis == 1) {
        /* Fused H * S^\dagger in a single pass. */
        qc2_float inv_sqrt2 = QC2_1_0 / QC2_SQRT(QC2_2_0);
        Qc2Gate1Q hs_dag = qc2_gate1q(
            qc2_cfrom_real(inv_sqrt2),
            qc2_cmplx(QC2_0_0, -inv_sqrt2),
            qc2_cfrom_real(inv_sqrt2),
            qc2_cmplx(QC2_0_0, inv_sqrt2)
        );
        qc2_apply_1q_matrix(reg, qubit, hs_dag);
    }

    return qc2_measure(reg, qubit);
}

int qc2_normalize(Qc2Register *reg) {
    if (!reg) return 0;

    #if defined(QC2_USE_OPENCL)
    if (reg->device_dirty) {
        qc2_float gpu_p0 = QC2_0_0;
        qc2_float gpu_p1 = QC2_0_0;
        if (qc2_internal_prob_bit_opencl(reg, 0, 0, &gpu_p0) &&
            qc2_internal_prob_bit_opencl(reg, 0, 1, &gpu_p1)) {
            qc2_float gpu_total = gpu_p0 + gpu_p1;
            if (gpu_total <= QC2_EPSILON) return 0;
            if (QC2_ABS(gpu_total - QC2_1_0) <= QC2_EPSILON) return 1;
            if (qc2_internal_scale_state_opencl(reg, QC2_1_0 / QC2_SQRT(gpu_total))) {
                return 1;
            }
        }
        qc2_internal_sync_to_host(reg);
    }
    #endif

    qc2_float total_prob = QC2_0_0;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel
    {
        qc2_float local_prob = QC2_0_0;
        long long omp_i;
        long long omp_n = (long long)reg->dim;
        #pragma omp for nowait
        for (omp_i = 0; omp_i < omp_n; omp_i++) {
            size_t i = (size_t)omp_i;
            local_prob += qc2_cnorm2(reg->amplitudes[i]);
        }
        #pragma omp critical
        total_prob += local_prob;
    }
    #else
    for (size_t i = 0; i < reg->dim; i++) {
        total_prob += qc2_cnorm2(reg->amplitudes[i]);
    }
    #endif

    if (total_prob <= QC2_EPSILON) return 0;
    if (QC2_ABS(total_prob - QC2_1_0) <= QC2_EPSILON) return 1;

    qc2_float inv_sqrt = QC2_1_0 / QC2_SQRT(total_prob);

    long long omp_i;
    long long omp_n = (long long)reg->dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        reg->amplitudes[i] = qc2_cscale(reg->amplitudes[i], inv_sqrt);
    }

    #if defined(QC2_USE_OPENCL)
    qc2_internal_sync_to_device(reg);
    #endif

    return 1;
}

qc2_float qc2_fidelity(const Qc2Register *reg1, const Qc2Register *reg2) {
    if (!reg1 || !reg2) return QC2_0_0;
    if (reg1->dim != reg2->dim) return QC2_0_0;

    #if defined(QC2_USE_OPENCL)
    if (reg1->device_dirty || reg2->device_dirty) {
        if (!reg1->device_dirty) qc2_internal_sync_to_device((Qc2Register*)reg1);
        if (!reg2->device_dirty) qc2_internal_sync_to_device((Qc2Register*)reg2);
        qc2_float gpu_fid = QC2_0_0;
        if (qc2_internal_fidelity_opencl(reg1, reg2, &gpu_fid)) {
            return gpu_fid;
        }
        qc2_internal_sync_to_host((Qc2Register*)reg1);
        qc2_internal_sync_to_host((Qc2Register*)reg2);
    }
    #endif

    qc2_float dot_re = QC2_0_0;
    qc2_float dot_im = QC2_0_0;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel
    {
        qc2_float local_re = QC2_0_0;
        qc2_float local_im = QC2_0_0;
        long long omp_i;
        long long omp_n = (long long)reg1->dim;
        #pragma omp for nowait
        for (omp_i = 0; omp_i < omp_n; omp_i++) {
            size_t i = (size_t)omp_i;
            qc2_float r1 = QC2_CREAL(reg1->amplitudes[i]);
            qc2_float i1 = QC2_CIMAG(reg1->amplitudes[i]);
            qc2_float r2 = QC2_CREAL(reg2->amplitudes[i]);
            qc2_float i2 = QC2_CIMAG(reg2->amplitudes[i]);
            local_re += r1 * r2 + i1 * i2;
            local_im += r1 * i2 - i1 * r2;
        }
        #pragma omp critical
        {
            dot_re += local_re;
            dot_im += local_im;
        }
    }
    #else
    for (size_t i = 0; i < reg1->dim; i++) {
        qc2_float r1 = QC2_CREAL(reg1->amplitudes[i]);
        qc2_float i1 = QC2_CIMAG(reg1->amplitudes[i]);
        qc2_float r2 = QC2_CREAL(reg2->amplitudes[i]);
        qc2_float i2 = QC2_CIMAG(reg2->amplitudes[i]);
        dot_re += r1 * r2 + i1 * i2;
        dot_im += r1 * i2 - i1 * r2;
    }
    #endif

    return dot_re * dot_re + dot_im * dot_im;
}

qc2_float* qc2_partial_trace(const Qc2Register *reg, const int *qubits_to_trace, 
                        int num_qubits, const int *remaining_qubits, int num_remaining) {
    if (!reg || !qubits_to_trace || !remaining_qubits || num_qubits < 1 || num_remaining < 1) {
        return NULL;
    }
    if (num_remaining >= (int)(sizeof(size_t) * 8)) return NULL;
    if (num_qubits > reg->n_qubits || num_remaining != reg->n_qubits - num_qubits) return NULL;
    if (reg->n_qubits > (int)(sizeof(uint64_t) * 8)) return NULL;

    uint64_t seen_mask = 0;
    for (int i = 0; i < num_qubits; i++) {
        if (qubits_to_trace[i] < 0 || qubits_to_trace[i] >= reg->n_qubits) return NULL;
        uint64_t b = (uint64_t)1 << qubits_to_trace[i];
        if ((seen_mask & b) != 0) return NULL;
        seen_mask |= b;
    }
    for (int i = 0; i < num_remaining; i++) {
        if (remaining_qubits[i] < 0 || remaining_qubits[i] >= reg->n_qubits) return NULL;
        uint64_t b = (uint64_t)1 << remaining_qubits[i];
        if ((seen_mask & b) != 0) return NULL;
        seen_mask |= b;
    }

    #if defined(QC2_USE_OPENCL)
    qc2_internal_sync_to_host((Qc2Register*)reg);
    #endif

    size_t reduced_dim = (size_t)1 << num_remaining;
    qc2_float *probs = (qc2_float*)calloc(reduced_dim, sizeof(qc2_float));
    if (!probs) return NULL;

    size_t full_dim = reg->dim;

    #if defined(QC2_USE_OPENMP)
    if (full_dim >= 4096 && reduced_dim <= 65536) {
        int alloc_failed = 0;
        #pragma omp parallel
        {
            qc2_float *local_probs = (qc2_float*)calloc(reduced_dim, sizeof(qc2_float));
            if (!local_probs) {
                #pragma omp critical
                alloc_failed = 1;
            } else {
                long long omp_i;
                long long omp_n = (long long)full_dim;
                #pragma omp for nowait
                for (omp_i = 0; omp_i < omp_n; omp_i++) {
                    size_t i = (size_t)omp_i;
                    size_t reduced_idx = 0;
                    for (int j = 0; j < num_remaining; j++) {
                        size_t bit = 1ULL << remaining_qubits[j];
                        if ((i & bit) != 0) {
                            reduced_idx |= (1ULL << j);
                        }
                    }
                    local_probs[reduced_idx] += qc2_cnorm2(reg->amplitudes[i]);
                }
                #pragma omp critical
                {
                    for (size_t r = 0; r < reduced_dim; r++) {
                        probs[r] += local_probs[r];
                    }
                }
                free(local_probs);
            }
        }
        if (alloc_failed) {
            free(probs);
            return NULL;
        }
        return probs;
    }
    #endif

    for (size_t i = 0; i < full_dim; i++) {
        size_t reduced_idx = 0;
        for (int j = 0; j < num_remaining; j++) {
            size_t bit = 1ULL << remaining_qubits[j];
            if ((i & bit) != 0) {
                reduced_idx |= (1ULL << j);
            }
        }

        probs[reduced_idx] += qc2_cnorm2(reg->amplitudes[i]);
    }

    return probs;
}

Qc2Register* qc2_copy(const Qc2Register *reg) {
    if (!reg) return NULL;

    #if defined(QC2_USE_OPENCL)
    qc2_internal_sync_to_host((Qc2Register*)reg);
    #endif

    Qc2Register *new_reg = qc2_create_register(reg->n_qubits);
    if (!new_reg) return NULL;

    memcpy(new_reg->amplitudes, reg->amplitudes, reg->dim * sizeof(qc2_complex));

    #if defined(QC2_USE_OPENCL)
    qc2_internal_sync_to_device(new_reg);
    #endif

    return new_reg;
}
