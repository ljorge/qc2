// QC v2.0
// This library is free software; you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
// This library is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
// You should have received a copy of the GNU Lesser General Public License along with this library; if not, see <https://www.gnu.org/licenses/>.
#include "qc2_internal.h"
#include <float.h>
#include <stdint.h>

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_ATOMICS__)
#include <stdatomic.h>
static atomic_flag qc2_init_lock = ATOMIC_FLAG_INIT;
static void qc2_lock(void) {
    while (atomic_flag_test_and_set_explicit(&qc2_init_lock, memory_order_acquire)) {}
}
static void qc2_unlock(void) {
    atomic_flag_clear_explicit(&qc2_init_lock, memory_order_release);
}
#else
static void qc2_lock(void) {}
static void qc2_unlock(void) {}
#endif
static int qc2_initialized = 0;

// Type used for random number generation
typedef uint64_t qlong;

// -- Randomness --
static _Thread_local qlong qc2_rng_state = 88172645463325252ULL; // Default non-zero seed (Thread Local)
static _Thread_local int qc2_rng_seeded = 0;

// Xorshift64 implementation
static qlong qc2_xorshift64(void) {
    qlong x = qc2_rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    return qc2_rng_state = x;
}

// Generate qfloat strictly in [0, 1)
static qfloat qc2_rand_float(void) {
    qlong r = qc2_xorshift64();

    #if defined(QC2_USE_FLOAT)
    // 24 bits of mantissa: top 24 bits divided by 2^24 guarantees [0, 1)
    return (qfloat)(r >> 40) * (1.0f / 16777216.0f);

    #elif defined(QC2_USE_DOUBLE)
    // 53 bits of mantissa: top 53 bits divided by 2^53 guarantees [0, 1)
    return (qfloat)(r >> 11) * (1.0 / 9007199254740992.0);

    #elif defined(QC2_USE_LONG_DOUBLE)
        #if defined(LDBL_MANT_DIG) && LDBL_MANT_DIG >= 64
        // Extended precision (80-bit/128-bit): full 64 bits divided by 2^64
        return (qfloat)r / 18446744073709551616.0L;
        #else
        // Fallback when long double is 64-bit IEEE-754 double
        return (qfloat)(r >> 11) * (1.0L / 9007199254740992.0L);
        #endif
    #endif
}

void qc2_seed(unsigned int seed) {
    if (seed == 0) seed = 123456789u; // Xorshift cannot handle 0
    qc2_rng_state = (qlong)seed;
    qc2_rng_seeded = 1;
    // Warm up
    qc2_xorshift64();
}

// -- Memory Abstraction --

/**
 * @brief internal wrapper for aligned memory allocation.
 *
 * Uses posix_memalign on Posix or _aligned_malloc on Windows.
 *
 * @param size bytes to allocate.
 * @return void* pointer to memory or NULL.
 */
void* qc2_malloc(size_t size) {
    #if defined(QC2_ALIGNED_MEMORY)
        #if defined(_WIN32)
        return _aligned_malloc(size, 64);
        #else
        void *ptr = NULL;
        if (posix_memalign(&ptr, 64, size) != 0) return NULL;
        return ptr;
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
void qc2_free(void *ptr) {
    #if defined(QC2_ALIGNED_MEMORY) && defined(_WIN32)
    _aligned_free(ptr);
    #else
    free(ptr);
    #endif
}

// -- Trig Tables --
#if defined(QC2_USE_TRIG_TABLES)
static qfloat *sin_table = NULL;

/**
 * @brief Initializes the pre-computed sine table.
 *
 * Allocated on heap to avoid large BSS capability.
 *
 * @return 1 on success, 0 on failure.
 */
int init_trig_tables(void) {
    if (sin_table) return 1;
    sin_table = qc2_malloc(Q_TRIG_TABLE_SIZE * sizeof(qfloat));
    if (!sin_table) return 0;

    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (int i = 0; i < Q_TRIG_TABLE_SIZE; i++) {
        qfloat angle = (qfloat)i * Q_PI_DOUBLE / (qfloat)Q_TRIG_TABLE_SIZE;
        sin_table[i] = Q_SIN(angle);
    }
    return 1;
}

/**
 * @brief Frees the trig table.
 */
void cleanup_trig_tables(void) {
    if (sin_table) {
        qc2_free(sin_table);
        sin_table = NULL;
    }
}

/**
 * @brief Fast sine lookup.
 *
 * @param theta Angle in radians.
 * @return Sine value from table.
 */
qfloat fast_sin(qfloat theta) {
    if (!sin_table || !isfinite(theta)) return Q_SIN(theta);
    theta = Q_FMOD(theta, Q_PI_DOUBLE);
    if (theta < Q_0_0) theta += Q_PI_DOUBLE;
    int index = (int)(theta * (qfloat)Q_TRIG_TABLE_SIZE / Q_PI_DOUBLE);
    if (index < 0 || index >= Q_TRIG_TABLE_SIZE) index = 0;
    return sin_table[index];
}

/**
 * @brief Fast cosine lookup using sine table.
 *
 * cos(x) = sin(x + PI/2)
 *
 * @param theta Angle in radians.
 * @return Cosine value.
 */
qfloat fast_cos(qfloat theta) {
    if (!sin_table || !isfinite(theta)) return Q_COS(theta);
    theta = Q_FMOD(theta, Q_PI_DOUBLE);
    if (theta < Q_0_0) theta += Q_PI_DOUBLE;
    int index = (int)(theta * (qfloat)Q_TRIG_TABLE_SIZE / Q_PI_DOUBLE);
    if (index < 0 || index >= Q_TRIG_TABLE_SIZE) index = 0;
    // cos(x) = sin(x + pi/2)
    index += Q_TRIG_TABLE_SIZE / 4;
    // Wrap around
    if (index >= Q_TRIG_TABLE_SIZE) index -= Q_TRIG_TABLE_SIZE;
    return sin_table[index];
}
#endif

// -- Init/Destroy --
int qc2_init(void) {
    if (!qc2_rng_seeded) {
        qc2_seed((unsigned)time(NULL) ^ (unsigned)(uintptr_t)&qc2_rng_state);
    }

    qc2_lock();
    if (qc2_initialized) {
        qc2_unlock();
        return 1;
    }

    #if defined(QC2_USE_TRIG_TABLES)
    if (!init_trig_tables()) {
        qc2_unlock();
        return 0;
    }
    #endif

    #if defined(QC2_USE_OPENCL)
    if (!init_opencl()) {
        #if defined(QC2_USE_TRIG_TABLES)
        cleanup_trig_tables();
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
    cleanup_trig_tables();
    #endif

    #if defined(QC2_USE_OPENCL)
    cleanup_opencl();
    #endif
    qc2_initialized = 0;
    qc2_unlock();
}

// -- Register Management --
QuantumRegister* create_register(int n_qubits) {
    if (n_qubits < 1 || n_qubits >= (int)(sizeof(size_t) * 8)) return NULL;

    size_t dim = (size_t)1 << n_qubits;
    if (dim > SIZE_MAX / sizeof(cfloat)) return NULL;

    QuantumRegister *reg = qc2_malloc(sizeof(QuantumRegister));
    if (!reg) return NULL;

    reg->n_qubits = n_qubits;
    reg->dim = dim;

    reg->amplitudes = qc2_malloc(reg->dim * sizeof(cfloat));
    if (!reg->amplitudes) {
        qc2_free(reg);
        return NULL;
    }

    // Initialize state to |0...0>
    memset(reg->amplitudes, 0, reg->dim * sizeof(cfloat));
    reg->amplitudes[0] = Q_1_0;

    #if defined(QC2_USE_OPENCL)
    // Initialization of device buffer is complex (fill vs copy).
    // Let's call a helper: qc2_opencl_init_register(reg);
    // For this refactor, I will declare `int qc2_opencl_init_register(QuantumRegister *reg)` in header.
    if (!qc2_opencl_init_register(reg)) {
        // If opencl init fails, we might just fail entirely or fallback?
        // Original code returned NULL if buffer creation failed.
        qc2_free(reg->amplitudes);
        qc2_free(reg);
        return NULL;
    }
    #endif

    return reg;
}

void destroy_register(QuantumRegister *reg) {
    if (!reg) return;

    if (reg->amplitudes) qc2_free(reg->amplitudes);

    #if defined(QC2_USE_OPENCL)
    // Helper: qc2_opencl_free_register(reg);
    qc2_opencl_free_register(reg);
    #endif

    qc2_free(reg);
}

void qc2_reset(QuantumRegister *reg) {
    if (!reg) return;

    memset(reg->amplitudes, 0, reg->dim * sizeof(cfloat));
    reg->amplitudes[0] = Q_1_0;

    #if defined(QC2_USE_OPENCL)
    qc2_opencl_reset_register(reg);
    #endif
}

void print_state(QuantumRegister *reg) {
    if (!reg) return;
    #if defined(QC2_USE_OPENCL)
    sync_to_host(reg);
    #endif
    printf("Quantum Register State (N=%d):\n", reg->n_qubits);

    for (size_t i = 0; i < reg->dim; i++) {
        cfloat amp = reg->amplitudes[i];
        if (Q_CABS(amp) > Q_PRINT_THRESHOLD) {
            printf("|%zu>: %.3" Q_FMT " + %.3" Q_FMT "i (prob: %.3" Q_FMT ")\n",
                    i, Q_CREAL(amp), Q_CIMAG(amp), Q_CABS(amp)*Q_CABS(amp));
        }
    }
}

// -- Measurement --

static qfloat get_prob_bit(const QuantumRegister *reg, int target_qubit, int bit_val) {
    if (!reg || target_qubit < 0 || target_qubit >= reg->n_qubits) return Q_0_0;
    #if defined(QC2_USE_OPENCL)
    sync_to_host((QuantumRegister*)reg);
    #endif

    qfloat prob = Q_0_0;
    size_t bit = 1ULL << target_qubit;

    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel
    {
        qfloat local_prob = Q_0_0;
        #pragma omp for nowait
        for (size_t i = 0; i < reg->dim; i++) {
            int is_one = (i & bit) != 0;
            if (is_one == bit_val) {
                qfloat mag = Q_CABS(reg->amplitudes[i]);
                local_prob += mag * mag;
            }
        }
        #pragma omp critical
        prob += local_prob;
    }
    #else
    for (size_t i = 0; i < reg->dim; i++) {
        int is_one = (i & bit) != 0;
        if (is_one == bit_val) {
            qfloat mag = Q_CABS(reg->amplitudes[i]);
            prob += mag * mag;
        }
    }
    #endif
    return prob;
}

qfloat get_prob_one(const QuantumRegister *reg, int target_qubit) {
    return get_prob_bit(reg, target_qubit, 1);
}

qfloat get_prob_zero(const QuantumRegister *reg, int target_qubit) {
    return get_prob_bit(reg, target_qubit, 0);
}

int measure(QuantumRegister *reg, int target_qubit) {
    if (!reg || target_qubit < 0 || target_qubit >= reg->n_qubits) return -1;
    #if defined(QC2_USE_OPENCL)
    sync_to_host(reg);
    #endif

    size_t bit = 1ULL << target_qubit;
    qfloat p0 = Q_0_0;
    qfloat p1 = Q_0_0;

    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel
    {
        qfloat local_p0 = Q_0_0;
        qfloat local_p1 = Q_0_0;
        #pragma omp for nowait
        for (size_t i = 0; i < reg->dim; i++) {
            qfloat mag = Q_CABS(reg->amplitudes[i]);
            qfloat p = mag * mag;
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
        qfloat mag = Q_CABS(reg->amplitudes[i]);
        qfloat p = mag * mag;
        if ((i & bit) != 0) p1 += p;
        else                p0 += p;
    }
    #endif

    qfloat total = p0 + p1;
    if (total <= Q_EPSILON) return -1;

    int result;
    if (p1 <= Q_0_0) {
        result = 0;
    } else if (p0 <= Q_0_0) {
        result = 1;
    } else {
        qfloat prob1 = p1 / total;
        qfloat r = qc2_rand_float();
        result = (r < prob1) ? 1 : 0;
    }

    qfloat denom = (result == 1) ? p1 : p0;
    qfloat norm_factor = (denom > Q_0_0) ? (Q_1_0 / Q_SQRT(denom)) : Q_0_0;

    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (size_t i = 0; i < reg->dim; i++) {
        int is_one = (i & bit) != 0;
        if (is_one == result) {
            reg->amplitudes[i] *= norm_factor;
        } else {
            reg->amplitudes[i] = Q_0_0;
        }
    }

    // Sync back to device
    #if defined(QC2_USE_OPENCL)
    sync_to_device(reg);
    #endif

    return result;
}

int* q_measure_multiple(QuantumRegister *reg, const int *qubits, int num_qubits) {
    if (!reg || !qubits || num_qubits < 1) return NULL;

    for (int i = 0; i < num_qubits; i++) {
        if (qubits[i] < 0 || qubits[i] >= reg->n_qubits) {
            return NULL;
        }
    }

    int *results = (int*)malloc((size_t)num_qubits * sizeof(int));
    if (!results) return NULL;

    for (int i = 0; i < num_qubits; i++) {
        results[i] = measure(reg, qubits[i]);
    }

    return results;
}

qfloat* q_measure_partial(const QuantumRegister *reg, const int *qubits, int num_qubits) {
    if (!reg || !qubits || num_qubits < 1) return NULL;

    qfloat *probs = (qfloat*)malloc((size_t)num_qubits * sizeof(qfloat));
    if (!probs) return NULL;

    for (int i = 0; i < num_qubits; i++) {
        if (qubits[i] < 0 || qubits[i] >= reg->n_qubits) {
            free(probs);
            return NULL;
        }
        probs[i] = get_prob_zero(reg, qubits[i]);
    }

    return probs;
}

int q_measure_basis(QuantumRegister *reg, int qubit, int basis) {
    if (!reg || qubit < 0 || qubit >= reg->n_qubits || basis < 0 || basis > 2) return -1;

    if (basis == 0) {
        q_hadamard(reg, qubit);
    } else if (basis == 1) {
        q_p_dagger(reg, qubit);
        q_hadamard(reg, qubit);
    }

    return measure(reg, qubit);
}

int q_normalize(QuantumRegister *reg) {
    if (!reg) return 0;

    #if defined(QC2_USE_OPENCL)
    sync_to_host(reg);
    #endif

    qfloat total_prob = Q_0_0;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel
    {
        qfloat local_prob = Q_0_0;
        #pragma omp for nowait
        for (size_t i = 0; i < reg->dim; i++) {
            qfloat mag = Q_CABS(reg->amplitudes[i]);
            local_prob += mag * mag;
        }
        #pragma omp critical
        total_prob += local_prob;
    }
    #else
    for (size_t i = 0; i < reg->dim; i++) {
        qfloat mag = Q_CABS(reg->amplitudes[i]);
        total_prob += mag * mag;
    }
    #endif

    if (total_prob <= Q_EPSILON) return 0;
    if (Q_ABS(total_prob - Q_1_0) <= Q_EPSILON) return 1;

    qfloat inv_sqrt = Q_1_0 / Q_SQRT(total_prob);

    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (size_t i = 0; i < reg->dim; i++) {
        reg->amplitudes[i] *= inv_sqrt;
    }

    #if defined(QC2_USE_OPENCL)
    sync_to_device(reg);
    #endif

    return 1;
}

qfloat q_fidelity(const QuantumRegister *reg1, const QuantumRegister *reg2) {
    if (!reg1 || !reg2) return Q_0_0;
    if (reg1->dim != reg2->dim) return Q_0_0;

    #if defined(QC2_USE_OPENCL)
    sync_to_host((QuantumRegister*)reg1);
    sync_to_host((QuantumRegister*)reg2);
    #endif

    qfloat dot_re = Q_0_0;
    qfloat dot_im = Q_0_0;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel
    {
        qfloat local_re = Q_0_0;
        qfloat local_im = Q_0_0;
        #pragma omp for nowait
        for (size_t i = 0; i < reg1->dim; i++) {
            qfloat r1 = Q_CREAL(reg1->amplitudes[i]);
            qfloat i1 = Q_CIMAG(reg1->amplitudes[i]);
            qfloat r2 = Q_CREAL(reg2->amplitudes[i]);
            qfloat i2 = Q_CIMAG(reg2->amplitudes[i]);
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
        qfloat r1 = Q_CREAL(reg1->amplitudes[i]);
        qfloat i1 = Q_CIMAG(reg1->amplitudes[i]);
        qfloat r2 = Q_CREAL(reg2->amplitudes[i]);
        qfloat i2 = Q_CIMAG(reg2->amplitudes[i]);
        dot_re += r1 * r2 + i1 * i2;
        dot_im += r1 * i2 - i1 * r2;
    }
    #endif

    return dot_re * dot_re + dot_im * dot_im;
}

qfloat* q_partial_trace(const QuantumRegister *reg, const int *qubits_to_trace, 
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
    sync_to_host((QuantumRegister*)reg);
    #endif

    size_t reduced_dim = (size_t)1 << num_remaining;
    qfloat *probs = (qfloat*)calloc(reduced_dim, sizeof(qfloat));
    if (!probs) return NULL;

    size_t full_dim = reg->dim;

    for (size_t i = 0; i < full_dim; i++) {
        size_t reduced_idx = 0;
        for (int j = 0; j < num_remaining; j++) {
            size_t bit = 1ULL << remaining_qubits[j];
            if ((i & bit) != 0) {
                reduced_idx |= (1ULL << j);
            }
        }

        qfloat prob = Q_CABS(reg->amplitudes[i]) * Q_CABS(reg->amplitudes[i]);
        probs[reduced_idx] += prob;
    }

    return probs;
}

QuantumRegister* q_copy(const QuantumRegister *reg) {
    if (!reg) return NULL;

    #if defined(QC2_USE_OPENCL)
    sync_to_host((QuantumRegister*)reg);
    #endif

    QuantumRegister *new_reg = create_register(reg->n_qubits);
    if (!new_reg) return NULL;

    memcpy(new_reg->amplitudes, reg->amplitudes, reg->dim * sizeof(cfloat));

    #if defined(QC2_USE_OPENCL)
    sync_to_device(new_reg);
    #endif

    return new_reg;
}
