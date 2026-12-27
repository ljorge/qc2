// QC2
// This library is free software; you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
// This library is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
// You should have received a copy of the GNU Lesser General Public License along with this library; if not, see <https://www.gnu.org/licenses/>.
#include "qc2_internal.h"

/* 4096 complex amplitudes = 64 KB in DOUBLE precision (fits comfortably in L1/L2). */
#define QC2_CACHE_BLOCK_BITS  12
#define QC2_CACHE_BLOCK_ELEMS ((size_t)1 << QC2_CACHE_BLOCK_BITS)

#ifdef QC2_DEBUG
static int is_unitary(qc2_complex u00, qc2_complex u01, qc2_complex u10, qc2_complex u11) {
    // Check U * U^dagger = I
    qc2_float mag0 = qc2_cnorm2(u00) + qc2_cnorm2(u01);
    qc2_float mag1 = qc2_cnorm2(u10) + qc2_cnorm2(u11);

    if (QC2_ABS(mag0 - QC2_1_0) > QC2_TEST_TOLERANCE) return 0;
    if (QC2_ABS(mag1 - QC2_1_0) > QC2_TEST_TOLERANCE) return 0;

    // Check orthogonality: row0 . row1* = 0
    // row0 = (u00, u01), row1 = (u10, u11)
    // dot = u00 * conj(u10) + u01 * conj(u11)
    qc2_float dot_real = QC2_CREAL(u00) * QC2_CREAL(u10) + QC2_CIMAG(u00) * QC2_CIMAG(u10) 
                    + QC2_CREAL(u01) * QC2_CREAL(u11) + QC2_CIMAG(u01) * QC2_CIMAG(u11);
    qc2_float dot_imag = -QC2_CREAL(u00) * QC2_CIMAG(u10) + QC2_CIMAG(u00) * QC2_CREAL(u10) 
                    - QC2_CREAL(u01) * QC2_CIMAG(u11) + QC2_CIMAG(u01) * QC2_CREAL(u11);

    if (QC2_ABS(dot_real) > QC2_TEST_TOLERANCE) return 0;
    if (QC2_ABS(dot_imag) > QC2_TEST_TOLERANCE) return 0;

    return 1;
}

static int is_unitary_4x4(const qc2_complex u[4][4]) {
    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            qc2_float sum_re = QC2_0_0;
            qc2_float sum_im = QC2_0_0;
            for (int k = 0; k < 4; k++) {
                qc2_float a_re = QC2_CREAL(u[row][k]);
                qc2_float a_im = QC2_CIMAG(u[row][k]);
                qc2_float b_re = QC2_CREAL(u[col][k]);
                qc2_float b_im = QC2_CIMAG(u[col][k]);
                // u[row][k] * conj(u[col][k])
                sum_re += a_re * b_re + a_im * b_im;
                sum_im += a_im * b_re - a_re * b_im;
            }
            qc2_float expected_re = (row == col) ? QC2_1_0 : QC2_0_0;
            if (QC2_ABS(sum_re - expected_re) > QC2_TEST_TOLERANCE) return 0;
            if (QC2_ABS(sum_im) > QC2_TEST_TOLERANCE) return 0;
        }
    }
    return 1;
}
#endif

/**
 * @brief Applies a general single-qubit gate defined by a 2x2 matrix.
 *
 * Optimized with single loop and bit-insertion for O(N) parallelism.
 *
 * @param reg Quantum Register
 * @param target_qubit Target qubit index
 * @param u00 Matrix element (0,0)
 * @param u01 Matrix element (0,1)
 * @param u10 Matrix element (1,0)
 * @param u11 Matrix element (1,1)
 * @return 1 on success, 0 on failure.
 */
static int apply_1q_gate(Qc2Register *reg, int target_qubit, qc2_complex u00, qc2_complex u01, qc2_complex u10, qc2_complex u11) {
    #ifdef QC2_DEBUG
    assert(is_unitary(u00, u01, u10, u11) && "Gate matrix is not unitary");
    #endif

    if (!reg) return 0;
    if (target_qubit < 0 || target_qubit >= reg->n_qubits) return 0;

    #if defined(QC2_USE_OPENCL)
    if (reg->device_amplitudes) {
        return qc2_internal_apply_gate_opencl(reg, target_qubit, u00, u01, u10, u11);
    }
    #endif

    size_t dim = reg->dim;
    size_t half_dim = dim >> 1;
    size_t target_bit = 1ULL << target_qubit;
    size_t mask_low = target_bit - 1;
    size_t mask_high = ~mask_low;

    if (dim >= (QC2_CACHE_BLOCK_ELEMS << 1)) {
        if (target_bit < QC2_CACHE_BLOCK_ELEMS) {
            size_t num_blocks = dim >> QC2_CACHE_BLOCK_BITS;
            size_t stride = target_bit << 1;
            long long omp_b;
            long long omp_nb = (long long)num_blocks;
            #if defined(QC2_USE_OPENMP)
            #pragma omp parallel for
            #endif
            for (omp_b = 0; omp_b < omp_nb; omp_b++) {
                qc2_complex *block = reg->amplitudes + ((size_t)omp_b << QC2_CACHE_BLOCK_BITS);
                for (size_t sub = 0; sub < QC2_CACHE_BLOCK_ELEMS; sub += stride) {
                    for (size_t j = 0; j < target_bit; j++) {
                        size_t idx0 = sub + j;
                        size_t idx1 = idx0 + target_bit;
                        qc2_complex a = block[idx0];
                        qc2_complex b = block[idx1];
                        block[idx0] = qc2_cadd(qc2_cmul(u00, a), qc2_cmul(u01, b));
                        block[idx1] = qc2_cadd(qc2_cmul(u10, a), qc2_cmul(u11, b));
                    }
                }
            }
        } else {
            size_t pair_blocks = half_dim >> QC2_CACHE_BLOCK_BITS;
            long long omp_b;
            long long omp_nb = (long long)pair_blocks;
            #if defined(QC2_USE_OPENMP)
            #pragma omp parallel for
            #endif
            for (omp_b = 0; omp_b < omp_nb; omp_b++) {
                size_t pair_base = (size_t)omp_b << QC2_CACHE_BLOCK_BITS;
                size_t idx0_base = (pair_base & mask_low) | ((pair_base & mask_high) << 1);
                qc2_complex *p0 = reg->amplitudes + idx0_base;
                qc2_complex *p1 = p0 + target_bit;
                for (size_t j = 0; j < QC2_CACHE_BLOCK_ELEMS; j++) {
                    qc2_complex a = p0[j];
                    qc2_complex b = p1[j];
                    p0[j] = qc2_cadd(qc2_cmul(u00, a), qc2_cmul(u01, b));
                    p1[j] = qc2_cadd(qc2_cmul(u10, a), qc2_cmul(u11, b));
                }
            }
        }
        return 1;
    }

    long long omp_i;
    long long omp_n = (long long)half_dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        // Insert zero at target_qubit position.
        size_t idx0 = (i & mask_low) | ((i & mask_high) << 1);
        size_t idx1 = idx0 | target_bit;

        qc2_complex a = reg->amplitudes[idx0];
        qc2_complex b = reg->amplitudes[idx1];

        reg->amplitudes[idx0] = qc2_cadd(qc2_cmul(u00, a), qc2_cmul(u01, b));
        reg->amplitudes[idx1] = qc2_cadd(qc2_cmul(u10, a), qc2_cmul(u11, b));
    }
    return 1;
}

/**
 * @brief Applies a general two-qubit gate defined by a 4x4 unitary matrix.
 *
 * Uses double bit-insertion for O(N/4) parallelism. Basis ordering matches
 * @c |qubit1,qubit2> ( @c qubit1 is the MSB of the 4x4 matrix index and
 * @c qubit2 is the LSB).
 *
 * @param reg Quantum Register
 * @param qubit1 First qubit index (MSB of the 4x4 matrix)
 * @param qubit2 Second qubit index (LSB of the 4x4 matrix)
 * @param u00 Matrix element (0,0)
 * @param u01 Matrix element (0,1)
 * @param u02 Matrix element (0,2)
 * @param u03 Matrix element (0,3)
 * @param u10 Matrix element (1,0)
 * @param u11 Matrix element (1,1)
 * @param u12 Matrix element (1,2)
 * @param u13 Matrix element (1,3)
 * @param u20 Matrix element (2,0)
 * @param u21 Matrix element (2,1)
 * @param u22 Matrix element (2,2)
 * @param u23 Matrix element (2,3)
 * @param u30 Matrix element (3,0)
 * @param u31 Matrix element (3,1)
 * @param u32 Matrix element (3,2)
 * @param u33 Matrix element (3,3)
 * @return 1 on success, 0 on failure.
 */
static int apply_2q_unitary(Qc2Register *reg, int qubit1, int qubit2,
                            qc2_complex u00, qc2_complex u01, qc2_complex u02, qc2_complex u03,
                            qc2_complex u10, qc2_complex u11, qc2_complex u12, qc2_complex u13,
                            qc2_complex u20, qc2_complex u21, qc2_complex u22, qc2_complex u23,
                            qc2_complex u30, qc2_complex u31, qc2_complex u32, qc2_complex u33) {
    #ifdef QC2_DEBUG
    const qc2_complex u_mat[4][4] = {
        {u00, u01, u02, u03},
        {u10, u11, u12, u13},
        {u20, u21, u22, u23},
        {u30, u31, u32, u33}
    };
    assert(is_unitary_4x4(u_mat) && "2-qubit gate matrix is not unitary");
    #endif

    if (!reg) return 0;
    if (qubit1 < 0 || qubit2 < 0 || qubit1 >= reg->n_qubits || qubit2 >= reg->n_qubits) return 0;
    if (qubit1 == qubit2) return 0;

    #if defined(QC2_USE_OPENCL)
    if (reg->device_amplitudes) {
        return qc2_internal_apply_2q_unitary_opencl(reg, qubit1, qubit2,
                                                    u00, u01, u02, u03,
                                                    u10, u11, u12, u13,
                                                    u20, u21, u22, u23,
                                                    u30, u31, u32, u33);
    }
    #endif

    size_t dim = reg->dim;
    size_t quarter_dim = dim >> 2;

    int min_q = (qubit1 < qubit2) ? qubit1 : qubit2;
    int max_q = (qubit1 > qubit2) ? qubit1 : qubit2;

    size_t min_bit = 1ULL << min_q;
    size_t max_bit = 1ULL << max_q;
    size_t mask_low = min_bit - 1;
    size_t bit_q1 = 1ULL << qubit1;
    size_t bit_q2 = 1ULL << qubit2;

    long long omp_i;
    long long omp_n = (long long)quarter_dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        size_t t1 = (i & mask_low) | ((i & ~mask_low) << 1);
        size_t idx_base = (t1 & (max_bit - 1)) | ((t1 & ~(max_bit - 1)) << 1);

        size_t idx0 = idx_base;
        size_t idx1 = idx_base | bit_q2;
        size_t idx2 = idx_base | bit_q1;
        size_t idx3 = idx_base | bit_q1 | bit_q2;

        qc2_complex a0 = reg->amplitudes[idx0];
        qc2_complex a1 = reg->amplitudes[idx1];
        qc2_complex a2 = reg->amplitudes[idx2];
        qc2_complex a3 = reg->amplitudes[idx3];

        reg->amplitudes[idx0] = qc2_cadd(qc2_cadd(qc2_cmul(u00, a0), qc2_cmul(u01, a1)),
                                         qc2_cadd(qc2_cmul(u02, a2), qc2_cmul(u03, a3)));
        reg->amplitudes[idx1] = qc2_cadd(qc2_cadd(qc2_cmul(u10, a0), qc2_cmul(u11, a1)),
                                         qc2_cadd(qc2_cmul(u12, a2), qc2_cmul(u13, a3)));
        reg->amplitudes[idx2] = qc2_cadd(qc2_cadd(qc2_cmul(u20, a0), qc2_cmul(u21, a1)),
                                         qc2_cadd(qc2_cmul(u22, a2), qc2_cmul(u23, a3)));
        reg->amplitudes[idx3] = qc2_cadd(qc2_cadd(qc2_cmul(u30, a0), qc2_cmul(u31, a1)),
                                         qc2_cadd(qc2_cmul(u32, a2), qc2_cmul(u33, a3)));
    }

    return 1;
}

/**
 * @brief Applies a controlled 2x2 matrix.
 *
 * Iterates only over states where control bit is 1.
 *
 * @param reg Quantum Register
 * @param control Control qubit index
 * @param target Target qubit index
 * @param u00 Matrix element (0,0)
 * @param u01 Matrix element (0,1)
 * @param u10 Matrix element (1,0)
 * @param u11 Matrix element (1,1)
 * @return 1 on success, 0 on failure.
 */
static int apply_controlled_gate(Qc2Register *reg, int control, int target, qc2_complex u00, qc2_complex u01, qc2_complex u10, qc2_complex u11) {
    #ifdef QC2_DEBUG
    assert(is_unitary(u00, u01, u10, u11) && "Controlled Gate matrix is not unitary");
    #endif
    if (!reg) return 0;
    if (control < 0 || target < 0 || control >= reg->n_qubits || target >= reg->n_qubits) return 0;
    if (control == target) return 0;

    #if defined(QC2_USE_OPENCL)
    if (reg->device_amplitudes) {
        return qc2_internal_apply_controlled_gate_opencl(reg, control, target, u00, u01, u10, u11);
    }
    #endif

    size_t dim = reg->dim;
    size_t quarter_dim = dim >> 2; // Total iterations = N/4 (states where C=1, T=0)

    // Calculate masks for double bit insertion
    int min_q = (control < target) ? control : target;
    int max_q = (control > target) ? control : target;

    size_t min_bit = 1ULL << min_q;
    size_t max_bit = 1ULL << max_q;

    // Masks to insert gaps at min_q and max_q
    size_t mask_low = min_bit - 1;
    // size_t mask_mid = (max_bit - 1) & ~mask_low;
    // size_t mask_high = ~(max_bit - 1);

    // Because we iterate only where Control=1, we need to know if Control is the Min or Max bit to determine insertion value.
    size_t control_mask = (1ULL << control);
    size_t target_mask  = (1ULL << target);

    if (dim >= (QC2_CACHE_BLOCK_ELEMS << 2)) {
        if (control < QC2_CACHE_BLOCK_BITS && target < QC2_CACHE_BLOCK_BITS) {
            size_t num_blocks = dim >> QC2_CACHE_BLOCK_BITS;
            size_t inner_iters = QC2_CACHE_BLOCK_ELEMS >> 2;
            long long omp_b;
            long long omp_nb = (long long)num_blocks;
            #if defined(QC2_USE_OPENMP)
            #pragma omp parallel for
            #endif
            for (omp_b = 0; omp_b < omp_nb; omp_b++) {
                qc2_complex *block = reg->amplitudes + ((size_t)omp_b << QC2_CACHE_BLOCK_BITS);
                for (size_t j = 0; j < inner_iters; j++) {
                    size_t t1 = (j & mask_low) | ((j & ~mask_low) << 1);
                    size_t t2 = (t1 & (max_bit - 1)) | ((t1 & ~(max_bit - 1)) << 1);
                    size_t idx0 = t2 | control_mask;
                    size_t idx1 = idx0 | target_mask;
                    qc2_complex a = block[idx0];
                    qc2_complex b = block[idx1];
                    block[idx0] = qc2_cadd(qc2_cmul(u00, a), qc2_cmul(u01, b));
                    block[idx1] = qc2_cadd(qc2_cmul(u10, a), qc2_cmul(u11, b));
                }
            }
        } else if (control >= QC2_CACHE_BLOCK_BITS && target < QC2_CACHE_BLOCK_BITS) {
            int control_b = control - QC2_CACHE_BLOCK_BITS;
            size_t c_b_bit = (size_t)1 << control_b;
            size_t c_b_mask_low = c_b_bit - 1;
            size_t active_blocks = (dim >> QC2_CACHE_BLOCK_BITS) >> 1;
            size_t stride = target_mask << 1;
            long long omp_b;
            long long omp_nb = (long long)active_blocks;
            #if defined(QC2_USE_OPENMP)
            #pragma omp parallel for
            #endif
            for (omp_b = 0; omp_b < omp_nb; omp_b++) {
                size_t bi = (size_t)omp_b;
                size_t blk = (bi & c_b_mask_low) | ((bi & ~c_b_mask_low) << 1) | c_b_bit;
                qc2_complex *block = reg->amplitudes + (blk << QC2_CACHE_BLOCK_BITS);
                for (size_t sub = 0; sub < QC2_CACHE_BLOCK_ELEMS; sub += stride) {
                    for (size_t j = 0; j < target_mask; j++) {
                        size_t idx0 = sub + j;
                        size_t idx1 = idx0 + target_mask;
                        qc2_complex a = block[idx0];
                        qc2_complex b = block[idx1];
                        block[idx0] = qc2_cadd(qc2_cmul(u00, a), qc2_cmul(u01, b));
                        block[idx1] = qc2_cadd(qc2_cmul(u10, a), qc2_cmul(u11, b));
                    }
                }
            }
        } else if (control < QC2_CACHE_BLOCK_BITS && target >= QC2_CACHE_BLOCK_BITS) {
            int target_b = target - QC2_CACHE_BLOCK_BITS;
            size_t t_b_bit = (size_t)1 << target_b;
            size_t t_b_mask_low = t_b_bit - 1;
            size_t num_block_pairs = (dim >> QC2_CACHE_BLOCK_BITS) >> 1;
            size_t stride = control_mask << 1;
            long long omp_b;
            long long omp_nb = (long long)num_block_pairs;
            #if defined(QC2_USE_OPENMP)
            #pragma omp parallel for
            #endif
            for (omp_b = 0; omp_b < omp_nb; omp_b++) {
                size_t bi = (size_t)omp_b;
                size_t blk0 = (bi & t_b_mask_low) | ((bi & ~t_b_mask_low) << 1);
                qc2_complex *p0 = reg->amplitudes + (blk0 << QC2_CACHE_BLOCK_BITS);
                qc2_complex *p1 = p0 + target_mask;
                for (size_t sub = 0; sub < QC2_CACHE_BLOCK_ELEMS; sub += stride) {
                    for (size_t j = 0; j < control_mask; j++) {
                        size_t idx = sub + control_mask + j;
                        qc2_complex a = p0[idx];
                        qc2_complex b = p1[idx];
                        p0[idx] = qc2_cadd(qc2_cmul(u00, a), qc2_cmul(u01, b));
                        p1[idx] = qc2_cadd(qc2_cmul(u10, a), qc2_cmul(u11, b));
                    }
                }
            }
        } else {
            size_t pair_blocks = quarter_dim >> QC2_CACHE_BLOCK_BITS;
            long long omp_b;
            long long omp_nb = (long long)pair_blocks;
            #if defined(QC2_USE_OPENMP)
            #pragma omp parallel for
            #endif
            for (omp_b = 0; omp_b < omp_nb; omp_b++) {
                size_t pair_base = (size_t)omp_b << QC2_CACHE_BLOCK_BITS;
                size_t t1 = (pair_base & mask_low) | ((pair_base & ~mask_low) << 1);
                size_t t2 = (t1 & (max_bit - 1)) | ((t1 & ~(max_bit - 1)) << 1);
                qc2_complex *p0 = reg->amplitudes + (t2 | control_mask);
                qc2_complex *p1 = p0 + target_mask;
                for (size_t j = 0; j < QC2_CACHE_BLOCK_ELEMS; j++) {
                    qc2_complex a = p0[j];
                    qc2_complex b = p1[j];
                    p0[j] = qc2_cadd(qc2_cmul(u00, a), qc2_cmul(u01, b));
                    p1[j] = qc2_cadd(qc2_cmul(u10, a), qc2_cmul(u11, b));
                }
            }
        }
        return 1;
    }

    long long omp_i;
    long long omp_n = (long long)quarter_dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        // We take 'i' (which has N-2 bits) and insert:
        // 1 at 'control' position
        // 0 at 'target' position

        // 1. Split i at min_q
        size_t t1 = (i & mask_low) | ((i & ~mask_low) << 1);
        // 2. Split result at max_q
        size_t t2 = (t1 & (max_bit - 1)) | ((t1 & ~(max_bit - 1)) << 1);

        // t2 has gaps at min_q and max_q (both 0)
        // Now fill gaps:
        // If min_q is control, add min_bit. Else if max_q is control, add max_bit.

        size_t idx0 = t2 | control_mask; // Sets Control=1, Target=0 (since target bit in t2 is 0)
        size_t idx1 = idx0 | target_mask; // Sets Control=1, Target=1

        qc2_complex a = reg->amplitudes[idx0];
        qc2_complex b = reg->amplitudes[idx1];

        reg->amplitudes[idx0] = qc2_cadd(qc2_cmul(u00, a), qc2_cmul(u01, b));
        reg->amplitudes[idx1] = qc2_cadd(qc2_cmul(u10, a), qc2_cmul(u11, b));
    }
    return 1;
}

// -- Single-Qubit Gate Fusion --

static int is_finite_gate_1q(const Qc2Gate1Q *g) {
    return isfinite(g->u00_re) && isfinite(g->u00_im) &&
           isfinite(g->u01_re) && isfinite(g->u01_im) &&
           isfinite(g->u10_re) && isfinite(g->u10_im) &&
           isfinite(g->u11_re) && isfinite(g->u11_im);
}

Qc2Gate1Q qc2_fuse_1q(Qc2Gate1Q first, Qc2Gate1Q second) {
    qc2_complex f00 = qc2_cmplx(first.u00_re, first.u00_im);
    qc2_complex f01 = qc2_cmplx(first.u01_re, first.u01_im);
    qc2_complex f10 = qc2_cmplx(first.u10_re, first.u10_im);
    qc2_complex f11 = qc2_cmplx(first.u11_re, first.u11_im);
    qc2_complex s00 = qc2_cmplx(second.u00_re, second.u00_im);
    qc2_complex s01 = qc2_cmplx(second.u01_re, second.u01_im);
    qc2_complex s10 = qc2_cmplx(second.u10_re, second.u10_im);
    qc2_complex s11 = qc2_cmplx(second.u11_re, second.u11_im);
    return qc2_gate1q(
        qc2_cadd(qc2_cmul(s00, f00), qc2_cmul(s01, f10)),
        qc2_cadd(qc2_cmul(s00, f01), qc2_cmul(s01, f11)),
        qc2_cadd(qc2_cmul(s10, f00), qc2_cmul(s11, f10)),
        qc2_cadd(qc2_cmul(s10, f01), qc2_cmul(s11, f11))
    );
}

int qc2_apply_1q_matrix(Qc2Register *reg, int target_qubit, Qc2Gate1Q gate) {
    if (!reg) return 0;
    if (!is_finite_gate_1q(&gate)) return 0;
    return apply_1q_gate(reg, target_qubit,
                         qc2_cmplx(gate.u00_re, gate.u00_im),
                         qc2_cmplx(gate.u01_re, gate.u01_im),
                         qc2_cmplx(gate.u10_re, gate.u10_im),
                         qc2_cmplx(gate.u11_re, gate.u11_im));
}

int qc2_apply_fused_1q_sequence(Qc2Register *reg, int target_qubit, const Qc2Gate1Q *gates, size_t count) {
    if (!reg || !gates || count == 0) return 0;
    if (target_qubit < 0 || target_qubit >= reg->n_qubits) return 0;
    for (size_t k = 0; k < count; k++) {
        if (!is_finite_gate_1q(&gates[k])) return 0;
    }
    Qc2Gate1Q acc = gates[0];
    for (size_t k = 1; k < count; k++) {
        acc = qc2_fuse_1q(acc, gates[k]);
    }
    return qc2_apply_1q_matrix(reg, target_qubit, acc);
}

int qc2_apply_controlled_1q_matrix(Qc2Register *reg, int control, int target, Qc2Gate1Q gate) {
    if (!reg) return 0;
    if (!is_finite_gate_1q(&gate)) return 0;
    return apply_controlled_gate(reg, control, target,
                                 qc2_cmplx(gate.u00_re, gate.u00_im),
                                 qc2_cmplx(gate.u01_re, gate.u01_im),
                                 qc2_cmplx(gate.u10_re, gate.u10_im),
                                 qc2_cmplx(gate.u11_re, gate.u11_im));
}

// -- Gates --

int qc2_pauli_x(Qc2Register *reg, int target_qubit) {
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(QC2_0_0), qc2_cfrom_real(QC2_1_0),
                         qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0));
}

int qc2_pauli_y(Qc2Register *reg, int target_qubit) {
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(QC2_0_0), qc2_cmplx(QC2_0_0, -QC2_1_0),
                         qc2_cmplx(QC2_0_0, QC2_1_0), qc2_cfrom_real(QC2_0_0));
}

int qc2_pauli_z(Qc2Register *reg, int target_qubit) {
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                         qc2_cfrom_real(QC2_0_0), qc2_cfrom_real(-QC2_1_0));
}

int qc2_hadamard(Qc2Register *reg, int target_qubit) {
    qc2_float s = QC2_1_0 / QC2_SQRT(QC2_2_0);
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(s), qc2_cfrom_real(s),
                         qc2_cfrom_real(s), qc2_cfrom_real(-s));
}

int qc2_phase(Qc2Register *reg, int target_qubit) {
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                         qc2_cfrom_real(QC2_0_0), qc2_cmplx(QC2_0_0, QC2_1_0));
}

int qc2_t_gate(Qc2Register *reg, int target_qubit) {
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                         qc2_cfrom_real(QC2_0_0), QC2_CEXP(qc2_cmplx(QC2_0_0, QC2_PI_QUARTER)));
}

int qc2_rx(Qc2Register *reg, int target_qubit, qc2_float theta) {
    if (!isfinite(theta)) return 0;
    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(cos_ht), qc2_cmplx(QC2_0_0, -sin_ht),
                         qc2_cmplx(QC2_0_0, -sin_ht), qc2_cfrom_real(cos_ht));
}

int qc2_ry(Qc2Register *reg, int target_qubit, qc2_float theta) {
    if (!isfinite(theta)) return 0;
    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(cos_ht), qc2_cfrom_real(-sin_ht),
                         qc2_cfrom_real(sin_ht), qc2_cfrom_real(cos_ht));
}

int qc2_rz(Qc2Register *reg, int target_qubit, qc2_float theta) {
    if (!isfinite(theta)) return 0;
    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);
    return apply_1q_gate(reg, target_qubit,
                         qc2_cmplx(cos_ht, -sin_ht), qc2_cfrom_real(QC2_0_0),
                         qc2_cfrom_real(QC2_0_0), qc2_cmplx(cos_ht, sin_ht));
}

int qc2_u3(Qc2Register *reg, int target_qubit, qc2_float theta, qc2_float phi, qc2_float lambda) {
    if (!isfinite(theta) || !isfinite(phi) || !isfinite(lambda)) return 0;
    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);

    qc2_complex exp_phi = qc2_cmplx(qc2_internal_fast_cos(phi), qc2_internal_fast_sin(phi));
    qc2_complex exp_lambda = qc2_cmplx(qc2_internal_fast_cos(lambda), qc2_internal_fast_sin(lambda));
    qc2_complex exp_phi_lambda = qc2_cmul(exp_phi, exp_lambda);

    qc2_complex u00 = qc2_cfrom_real(cos_ht);
    qc2_complex u01 = qc2_cscale(exp_lambda, -sin_ht);
    qc2_complex u10 = qc2_cscale(exp_phi, sin_ht);
    qc2_complex u11 = qc2_cscale(exp_phi_lambda, cos_ht);

    return apply_1q_gate(reg, target_qubit, u00, u01, u10, u11);
}

int qc2_cnot(Qc2Register *reg, int control, int target) {
    return apply_controlled_gate(reg, control, target,
                                 qc2_cfrom_real(QC2_0_0), qc2_cfrom_real(QC2_1_0),
                                 qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0));
}

int qc2_cy(Qc2Register *reg, int control, int target) {
    return apply_controlled_gate(reg, control, target,
                                 qc2_cfrom_real(QC2_0_0), qc2_cmplx(QC2_0_0, -QC2_1_0),
                                 qc2_cmplx(QC2_0_0, QC2_1_0), qc2_cfrom_real(QC2_0_0));
}

int qc2_cz(Qc2Register *reg, int control, int target) {
    return apply_controlled_gate(reg, control, target,
                                 qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                                 qc2_cfrom_real(QC2_0_0), qc2_cfrom_real(-QC2_1_0));
}

int qc2_cp(Qc2Register *reg, int control, int target, qc2_float theta) {
    if (!isfinite(theta)) return 0;
    qc2_complex phase = qc2_cmplx(qc2_internal_fast_cos(theta), qc2_internal_fast_sin(theta));
    return apply_controlled_gate(reg, control, target,
                                 qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                                 qc2_cfrom_real(QC2_0_0), phase);
}

// OPTIMIZED SWAP
int qc2_swap(Qc2Register *reg, int qubit1, int qubit2) {
    if (!reg) return 0;
    if (qubit1 < 0 || qubit2 < 0 || qubit1 >= reg->n_qubits || qubit2 >= reg->n_qubits) return 0;
    if (qubit1 == qubit2) return 0;

    #if defined(QC2_USE_OPENCL)
    if (reg->device_amplitudes) {
        return qc2_internal_apply_swap_gate_opencl(reg, qubit1, qubit2);
    }
    #endif

    size_t dim = reg->dim;
    size_t quarter_dim = dim >> 2;

    int min_q = (qubit1 < qubit2) ? qubit1 : qubit2;
    int max_q = (qubit1 > qubit2) ? qubit1 : qubit2;
    // We iterate states where q1 != q2.
    // Specifically: q1=0, q2=1 AND q1=1, q2=0.
    // Actually we can iterate over indices with 0 at q1 and 0 at q2, then construct the two swap variants.

    size_t min_bit = 1ULL << min_q;
    size_t max_bit = 1ULL << max_q;

    size_t mask_low = min_bit - 1;
    // size_t mask_mid = (max_bit - 1) & ~mask_low;
    // size_t mask_high = ~(max_bit - 1);

    // Actually, simpler logic for masks:
    // We just insert two gaps at min_q and max_q.
    // Loop i goes 0..dim/4.

    long long omp_i;
    long long omp_n = (long long)quarter_dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        // Insert gap at min_q
        size_t t1 = (i & mask_low) | ((i & ~mask_low) << 1);
        // Insert gap at max_q (which is shifted by 1 relative to i if max_q > min_q)
        // Note: min_q is bit index. max_q is bit index.
        // t1 has a 0 at min_q.
        // We need to insert a 0 at max_q.
        // Since t1 has expanded, the bit index for max_q in t1 is unchanged IF max_q > min_q?
        // No, indices > min_q correspond to bits >= min_q+1.
        // So max_q corresponds to position max_q.
        // So we mask t1 at max_bit.

        size_t idx_base = (t1 & (max_bit - 1)) | ((t1 & ~(max_bit - 1)) << 1);

        // idx_base has 0 at min_q and 0 at max_q.

        // State 01: min=0, max=1 (if q1=min, q2=max => q1=0, q2=1)
        // OR q1=max, q2=min => q1=1, q2=0

        // We want to swap state (...0...1...) with (...1...0...)
        // idxA = idx_base | max_bit; // 0 at min, 1 at max
        // idxB = idx_base | min_bit; // 1 at min, 0 at max

        size_t idxA = idx_base | max_bit;
        size_t idxB = idx_base | min_bit;

        qc2_complex tmp = reg->amplitudes[idxA];
        reg->amplitudes[idxA] = reg->amplitudes[idxB];
        reg->amplitudes[idxB] = tmp;
    }
    return 1;
}

int qc2_ccnot(Qc2Register *reg, int control1, int control2, int target) {
    if (!reg) return 0;
    if (control1 < 0 || control2 < 0 || target < 0 ||
        control1 >= reg->n_qubits || control2 >= reg->n_qubits || target >= reg->n_qubits) return 0;
    if (control1 == control2 || control1 == target || control2 == target) return 0;

    #if defined(QC2_USE_OPENCL)
    if (reg->device_amplitudes) {
        return qc2_internal_apply_toffoli_gate_opencl(reg, control1, control2, target,
                                                      qc2_cfrom_real(QC2_0_0), qc2_cfrom_real(QC2_1_0),
                                                      qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0));
    }
    #endif

    size_t dim = reg->dim;
    size_t eighth_dim = dim >> 3;

    // Sort bits for insertion: q0 < q1 < q2
    int q_sorted[3] = {control1, control2, target};
    if (q_sorted[0] > q_sorted[1]) { int temp = q_sorted[0]; q_sorted[0] = q_sorted[1]; q_sorted[1] = temp; }
    if (q_sorted[1] > q_sorted[2]) { int temp = q_sorted[1]; q_sorted[1] = q_sorted[2]; q_sorted[2] = temp; }
    if (q_sorted[0] > q_sorted[1]) { int temp = q_sorted[0]; q_sorted[0] = q_sorted[1]; q_sorted[1] = temp; }

    int q0 = q_sorted[0];
    int q1 = q_sorted[1];
    int q2 = q_sorted[2];

    size_t mask0 = (1ULL << q0) - 1;
    size_t mask1 = (1ULL << q1) - 1;
    size_t mask2 = (1ULL << q2) - 1;

    size_t bit_c1 = 1ULL << control1;
    size_t bit_c2 = 1ULL << control2;
    size_t bit_t  = 1ULL << target;
    size_t fixed_bits = bit_c1 | bit_c2; // We want c1=1, c2=1, t=0 (from insertion)

    long long omp_i;
    long long omp_n = (long long)eighth_dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        // Insert gap at q0
        size_t t0 = (i & mask0) | ((i & ~mask0) << 1);
        // Insert gap at q1
        size_t t1 = (t0 & mask1) | ((t0 & ~mask1) << 1);
        // Insert gap at q2
        size_t t2 = (t1 & mask2) | ((t1 & ~mask2) << 1);

        size_t idx0 = t2 | fixed_bits; // c1=1, c2=1, t=0
        size_t idx1 = idx0 | bit_t;    // c1=1, c2=1, t=1

        qc2_complex tmp = reg->amplitudes[idx0];
        reg->amplitudes[idx0] = reg->amplitudes[idx1];
        reg->amplitudes[idx1] = tmp;
    }

    return 1;
}

int qc2_identity(Qc2Register *reg, int target_qubit) {
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                         qc2_cfrom_real(QC2_0_0), qc2_cfrom_real(QC2_1_0));
}

int qc2_sqrt_x(Qc2Register *reg, int target_qubit) {
    qc2_float half = QC2_1_0 / QC2_2_0;
    qc2_complex sqrt_half = qc2_cmplx(half, half);
    qc2_complex sqrt_half_conj = qc2_cmplx(half, -half);
    return apply_1q_gate(reg, target_qubit, sqrt_half, sqrt_half_conj, sqrt_half_conj, sqrt_half);
}

int qc2_sqrt_y(Qc2Register *reg, int target_qubit) {
    qc2_float half = QC2_1_0 / QC2_2_0;
    qc2_complex p = qc2_cmplx(half, half);
    qc2_complex m = qc2_cmplx(-half, -half);
    return apply_1q_gate(reg, target_qubit, p, m, p, p);
}

int qc2_sqrt_z(Qc2Register *reg, int target_qubit) {
    return qc2_phase(reg, target_qubit);
}

int qc2_u1(Qc2Register *reg, int target_qubit, qc2_float lambda) {
    if (!isfinite(lambda)) return 0;
    qc2_complex phase = qc2_cmplx(qc2_internal_fast_cos(lambda), qc2_internal_fast_sin(lambda));
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                         qc2_cfrom_real(QC2_0_0), phase);
}

int qc2_u2(Qc2Register *reg, int target_qubit, qc2_float phi, qc2_float lambda) {
    if (!isfinite(phi) || !isfinite(lambda)) return 0;
    qc2_float inv_sqrt_2 = QC2_1_0 / QC2_SQRT(QC2_2_0);
    qc2_complex exp_phi = qc2_cmplx(qc2_internal_fast_cos(phi), qc2_internal_fast_sin(phi));
    qc2_complex exp_lambda = qc2_cmplx(qc2_internal_fast_cos(lambda), qc2_internal_fast_sin(lambda));
    qc2_complex exp_phi_lambda = qc2_cmul(exp_phi, exp_lambda);
    
    qc2_complex u00 = qc2_cfrom_real(inv_sqrt_2);
    qc2_complex u01 = qc2_cscale(exp_lambda, -inv_sqrt_2);
    qc2_complex u10 = qc2_cscale(exp_phi, inv_sqrt_2);
    qc2_complex u11 = qc2_cscale(exp_phi_lambda, inv_sqrt_2);
    
    return apply_1q_gate(reg, target_qubit, u00, u01, u10, u11);
}

int qc2_p_dagger(Qc2Register *reg, int target_qubit) {
    return apply_1q_gate(reg, target_qubit,
                         qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                         qc2_cfrom_real(QC2_0_0), qc2_cmplx(QC2_0_0, -QC2_1_0));
}

int qc2_hadamard_row(Qc2Register *reg, int first_qubit, int num_qubits) {
    if (!reg) return 0;
    if (first_qubit < 0 || num_qubits < 1) return 0;
    if (first_qubit >= reg->n_qubits || num_qubits > reg->n_qubits - first_qubit) return 0;

    int end_qubit = first_qubit + num_qubits;
    int start_qubit = first_qubit;

    if (
        #if defined(QC2_USE_OPENCL)
        reg->device_amplitudes == NULL &&
        #endif
        num_qubits >= 2 && first_qubit < QC2_CACHE_BLOCK_BITS && reg->dim >= QC2_CACHE_BLOCK_ELEMS) {
        int low_end = (end_qubit < QC2_CACHE_BLOCK_BITS) ? end_qubit : QC2_CACHE_BLOCK_BITS;
        if (low_end - first_qubit >= 2) {
            qc2_float inv_sqrt2 = QC2_1_0 / QC2_SQRT(QC2_2_0);
            size_t num_blocks = reg->dim >> QC2_CACHE_BLOCK_BITS;
            long long omp_b;
            long long omp_nb = (long long)num_blocks;
            #if defined(QC2_USE_OPENMP)
            #pragma omp parallel for
            #endif
            for (omp_b = 0; omp_b < omp_nb; omp_b++) {
                qc2_complex *block = reg->amplitudes + ((size_t)omp_b << QC2_CACHE_BLOCK_BITS);
                for (int q = first_qubit; q < low_end; q++) {
                    size_t tbit = (size_t)1 << q;
                    size_t stride = tbit << 1;
                    for (size_t sub = 0; sub < QC2_CACHE_BLOCK_ELEMS; sub += stride) {
                        for (size_t j = 0; j < tbit; j++) {
                            size_t idx0 = sub + j;
                            size_t idx1 = idx0 + tbit;
                            qc2_complex a = block[idx0];
                            qc2_complex b = block[idx1];
                            block[idx0] = qc2_cscale(qc2_cadd(a, b), inv_sqrt2);
                            block[idx1] = qc2_cscale(qc2_cadd(a, qc2_cscale(b, -QC2_1_0)), inv_sqrt2);
                        }
                    }
                }
            }
            start_qubit = low_end;
        }
    }

    for (int i = start_qubit; i < end_qubit; i++) {
        if (!qc2_hadamard(reg, i)) return 0;
    }
    return 1;
}

int qc2_walsh(Qc2Register *reg) {
    if (!reg) return 0;
    return qc2_hadamard_row(reg, 0, reg->n_qubits);
}

int qc2_ch(Qc2Register *reg, int control, int target) {
    qc2_float inv_sqrt_2 = QC2_1_0 / QC2_SQRT(QC2_2_0);
    return apply_controlled_gate(reg, control, target,
                                 qc2_cfrom_real(inv_sqrt_2), qc2_cfrom_real(inv_sqrt_2),
                                 qc2_cfrom_real(inv_sqrt_2), qc2_cfrom_real(-inv_sqrt_2));
}

int qc2_cs(Qc2Register *reg, int control, int target) {
    return apply_controlled_gate(reg, control, target,
                                 qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                                 qc2_cfrom_real(QC2_0_0), qc2_cmplx(QC2_0_0, QC2_1_0));
}

int qc2_ct(Qc2Register *reg, int control, int target) {
    return apply_controlled_gate(reg, control, target,
                                 qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                                 qc2_cfrom_real(QC2_0_0), QC2_CEXP(qc2_cmplx(QC2_0_0, QC2_PI_QUARTER)));
}

int qc2_crx(Qc2Register *reg, int control, int target, qc2_float theta) {
    if (!isfinite(theta)) return 0;
    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);
    return apply_controlled_gate(reg, control, target,
                                 qc2_cfrom_real(cos_ht), qc2_cmplx(QC2_0_0, -sin_ht),
                                 qc2_cmplx(QC2_0_0, -sin_ht), qc2_cfrom_real(cos_ht));
}

int qc2_cry(Qc2Register *reg, int control, int target, qc2_float theta) {
    if (!isfinite(theta)) return 0;
    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);
    return apply_controlled_gate(reg, control, target,
                                 qc2_cfrom_real(cos_ht), qc2_cfrom_real(-sin_ht),
                                 qc2_cfrom_real(sin_ht), qc2_cfrom_real(cos_ht));
}

int qc2_crz(Qc2Register *reg, int control, int target, qc2_float theta) {
    if (!isfinite(theta)) return 0;
    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);
    return apply_controlled_gate(reg, control, target,
                                 qc2_cmplx(cos_ht, -sin_ht), qc2_cfrom_real(QC2_0_0),
                                 qc2_cfrom_real(QC2_0_0), qc2_cmplx(cos_ht, sin_ht));
}

int qc2_cu1(Qc2Register *reg, int control, int target, qc2_float lambda) {
    return qc2_cp(reg, control, target, lambda);
}

int qc2_cu(Qc2Register *reg, int control, int target,
           qc2_float theta, qc2_float phi, qc2_float lambda, qc2_float gamma) {
    if (!isfinite(theta) || !isfinite(phi) || !isfinite(lambda) || !isfinite(gamma)) return 0;
    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);

    qc2_complex exp_gamma = qc2_cmplx(qc2_internal_fast_cos(gamma), qc2_internal_fast_sin(gamma));
    qc2_complex exp_phi = qc2_cmplx(qc2_internal_fast_cos(phi), qc2_internal_fast_sin(phi));
    qc2_complex exp_lambda = qc2_cmplx(qc2_internal_fast_cos(lambda), qc2_internal_fast_sin(lambda));
    qc2_complex exp_phi_lambda = qc2_cmul(exp_phi, exp_lambda);

    qc2_complex u00 = qc2_cscale(exp_gamma, cos_ht);
    qc2_complex u01 = qc2_cscale(qc2_cmul(exp_gamma, exp_lambda), -sin_ht);
    qc2_complex u10 = qc2_cscale(qc2_cmul(exp_gamma, exp_phi), sin_ht);
    qc2_complex u11 = qc2_cscale(qc2_cmul(exp_gamma, exp_phi_lambda), cos_ht);

    return apply_controlled_gate(reg, control, target, u00, u01, u10, u11);
}

int qc2_cu2(Qc2Register *reg, int control, int target, qc2_float phi, qc2_float lambda) {
    return qc2_cu(reg, control, target, QC2_PI_HALF, phi, lambda, QC2_0_0);
}

int qc2_cu3(Qc2Register *reg, int control, int target, qc2_float theta, qc2_float phi, qc2_float lambda) {
    return qc2_cu(reg, control, target, theta, phi, lambda, QC2_0_0);
}

int qc2_iswap(Qc2Register *reg, int qubit1, int qubit2) {
    if (!reg) return 0;
    if (qubit1 < 0 || qubit2 < 0 || qubit1 >= reg->n_qubits || qubit2 >= reg->n_qubits) return 0;
    if (qubit1 == qubit2) return 0;

    #if defined(QC2_USE_OPENCL)
    if (reg->device_amplitudes) {
        return qc2_internal_apply_iswap_gate_opencl(reg, qubit1, qubit2);
    }
    #endif

    size_t dim = reg->dim;
    size_t quarter_dim = dim >> 2;

    int min_q = (qubit1 < qubit2) ? qubit1 : qubit2;
    int max_q = (qubit1 > qubit2) ? qubit1 : qubit2;

    size_t min_bit = 1ULL << min_q;
    size_t max_bit = 1ULL << max_q;
    size_t mask_low = min_bit - 1;

    long long omp_i;
    long long omp_n = (long long)quarter_dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        size_t t1 = (i & mask_low) | ((i & ~mask_low) << 1);
        size_t idx_base = (t1 & (max_bit - 1)) | ((t1 & ~(max_bit - 1)) << 1);

        //size_t idx00 = idx_base;
        size_t idx01 = idx_base | min_bit;
        size_t idx10 = idx_base | max_bit;
        //size_t idx11 = idx_base | min_bit | max_bit;

        qc2_complex amp01 = reg->amplitudes[idx01];
        qc2_complex amp10 = reg->amplitudes[idx10];

        reg->amplitudes[idx01] = qc2_cmul(QC2_I, amp10);
        reg->amplitudes[idx10] = qc2_cmul(QC2_I, amp01);
    }
    return 1;
}

int qc2_sqrt_cnot(Qc2Register *reg, int control, int target) {
    qc2_float half = QC2_1_0 / QC2_2_0;
    qc2_complex sqrt_half = qc2_cmplx(half, half);
    qc2_complex sqrt_half_conj = qc2_cmplx(half, -half);
    return apply_controlled_gate(reg, control, target, sqrt_half, sqrt_half_conj, sqrt_half_conj, sqrt_half);
}

int qc2_rxx(Qc2Register *reg, int qubit1, int qubit2, qc2_float theta) {
    if (!reg || !isfinite(theta)) return 0;
    if (qubit1 < 0 || qubit2 < 0 || qubit1 >= reg->n_qubits || qubit2 >= reg->n_qubits) return 0;
    if (qubit1 == qubit2) return 0;

    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);
    qc2_complex c = qc2_cfrom_real(cos_ht);
    qc2_complex z = qc2_cfrom_real(QC2_0_0);
    qc2_complex nis = qc2_cmplx(QC2_0_0, -sin_ht);

    return apply_2q_unitary(reg, qubit1, qubit2,
                            c, z, z, nis,
                            z, c, nis, z,
                            z, nis, c, z,
                            nis, z, z, c);
}

int qc2_ryy(Qc2Register *reg, int qubit1, int qubit2, qc2_float theta) {
    if (!reg || !isfinite(theta)) return 0;
    if (qubit1 < 0 || qubit2 < 0 || qubit1 >= reg->n_qubits || qubit2 >= reg->n_qubits) return 0;
    if (qubit1 == qubit2) return 0;

    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);
    qc2_complex c = qc2_cfrom_real(cos_ht);
    qc2_complex z = qc2_cfrom_real(QC2_0_0);
    qc2_complex pis = qc2_cmplx(QC2_0_0, sin_ht);
    qc2_complex nis = qc2_cmplx(QC2_0_0, -sin_ht);

    return apply_2q_unitary(reg, qubit1, qubit2,
                            c, z, z, pis,
                            z, c, nis, z,
                            z, nis, c, z,
                            pis, z, z, c);
}

int qc2_rzz(Qc2Register *reg, int qubit1, int qubit2, qc2_float theta) {
    if (!reg || !isfinite(theta)) return 0;
    if (qubit1 < 0 || qubit2 < 0 || qubit1 >= reg->n_qubits || qubit2 >= reg->n_qubits) return 0;
    if (qubit1 == qubit2) return 0;

    qc2_float half_theta = theta / QC2_2_0;
    qc2_float cos_ht = qc2_internal_fast_cos(half_theta);
    qc2_float sin_ht = qc2_internal_fast_sin(half_theta);
    qc2_complex z = qc2_cfrom_real(QC2_0_0);
    qc2_complex exp_minus = qc2_cmplx(cos_ht, -sin_ht);
    qc2_complex exp_plus = qc2_cmplx(cos_ht, sin_ht);

    return apply_2q_unitary(reg, qubit1, qubit2,
                            exp_minus, z, z, z,
                            z, exp_plus, z, z,
                            z, z, exp_plus, z,
                            z, z, z, exp_minus);
}

int qc2_ecr(Qc2Register *reg, int qubit1, int qubit2) {
    if (!reg) return 0;
    if (qubit1 < 0 || qubit2 < 0 || qubit1 >= reg->n_qubits || qubit2 >= reg->n_qubits) return 0;
    if (qubit1 == qubit2) return 0;

    qc2_float s = QC2_1_0 / QC2_SQRT(QC2_2_0);
    qc2_complex z = qc2_cfrom_real(QC2_0_0);
    qc2_complex rs = qc2_cfrom_real(s);
    qc2_complex pis = qc2_cmplx(QC2_0_0, s);
    qc2_complex nis = qc2_cmplx(QC2_0_0, -s);
    return apply_2q_unitary(reg, qubit1, qubit2,
                            z, z, rs, pis,
                            z, z, pis, rs,
                            rs, nis, z, z,
                            nis, rs, z, z);
}

int qc2_fredkin(Qc2Register *reg, int control, int target1, int target2) {
    if (!reg) return 0;
    if (control < 0 || target1 < 0 || target2 < 0 ||
        control >= reg->n_qubits || target1 >= reg->n_qubits || target2 >= reg->n_qubits) return 0;
    if (control == target1 || control == target2 || target1 == target2) return 0;

    #if defined(QC2_USE_OPENCL)
    if (reg->device_amplitudes) {
        return qc2_internal_apply_fredkin_gate_opencl(reg, control, target1, target2);
    }
    #endif

    size_t dim = reg->dim;
    size_t eighth_dim = dim >> 3;

    int q_sorted[3] = {control, target1, target2};
    if (q_sorted[0] > q_sorted[1]) { int temp = q_sorted[0]; q_sorted[0] = q_sorted[1]; q_sorted[1] = temp; }
    if (q_sorted[1] > q_sorted[2]) { int temp = q_sorted[1]; q_sorted[1] = q_sorted[2]; q_sorted[2] = temp; }
    if (q_sorted[0] > q_sorted[1]) { int temp = q_sorted[0]; q_sorted[0] = q_sorted[1]; q_sorted[1] = temp; }

    int q0 = q_sorted[0];
    int q1 = q_sorted[1];
    int q2 = q_sorted[2];

    size_t mask0 = (1ULL << q0) - 1;
    size_t mask1 = (1ULL << q1) - 1;
    size_t mask2 = (1ULL << q2) - 1;

    size_t bit_c = 1ULL << control;
    size_t bit_t1 = 1ULL << target1;
    size_t bit_t2 = 1ULL << target2;
    size_t fixed_bits = bit_c;

    long long omp_i;
    long long omp_n = (long long)eighth_dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        size_t t0 = (i & mask0) | ((i & ~mask0) << 1);
        size_t t1 = (t0 & mask1) | ((t0 & ~mask1) << 1);
        size_t t2 = (t1 & mask2) | ((t1 & ~mask2) << 1);

        size_t idx_base = t2 | fixed_bits;
        size_t idx_t1_0_t2_1 = idx_base | bit_t2;
        size_t idx_t1_1_t2_0 = idx_base | bit_t1;

        qc2_complex tmp = reg->amplitudes[idx_t1_0_t2_1];
        reg->amplitudes[idx_t1_0_t2_1] = reg->amplitudes[idx_t1_1_t2_0];
        reg->amplitudes[idx_t1_1_t2_0] = tmp;
    }

    return 1;
}

int qc2_cch(Qc2Register *reg, int control1, int control2, int target) {
    if (!reg) return 0;
    if (control1 < 0 || control2 < 0 || target < 0 ||
        control1 >= reg->n_qubits || control2 >= reg->n_qubits || target >= reg->n_qubits) return 0;
    if (control1 == control2 || control1 == target || control2 == target) return 0;

    qc2_float inv_sqrt_2 = QC2_1_0 / QC2_SQRT(QC2_2_0);

    #if defined(QC2_USE_OPENCL)
    if (reg->device_amplitudes) {
        return qc2_internal_apply_toffoli_gate_opencl(reg, control1, control2, target,
                                                      qc2_cfrom_real(inv_sqrt_2), qc2_cfrom_real(inv_sqrt_2),
                                                      qc2_cfrom_real(inv_sqrt_2), qc2_cfrom_real(-inv_sqrt_2));
    }
    #endif

    size_t dim = reg->dim;
    size_t eighth_dim = dim >> 3;

    int q_sorted[3] = {control1, control2, target};
    if (q_sorted[0] > q_sorted[1]) { int temp = q_sorted[0]; q_sorted[0] = q_sorted[1]; q_sorted[1] = temp; }
    if (q_sorted[1] > q_sorted[2]) { int temp = q_sorted[1]; q_sorted[1] = q_sorted[2]; q_sorted[2] = temp; }
    if (q_sorted[0] > q_sorted[1]) { int temp = q_sorted[0]; q_sorted[0] = q_sorted[1]; q_sorted[1] = temp; }

    int q0 = q_sorted[0];
    int q1 = q_sorted[1];
    int q2 = q_sorted[2];

    size_t mask0 = (1ULL << q0) - 1;
    size_t mask1 = (1ULL << q1) - 1;
    size_t mask2 = (1ULL << q2) - 1;

    size_t bit_c1 = 1ULL << control1;
    size_t bit_c2 = 1ULL << control2;
    size_t bit_t = 1ULL << target;
    size_t fixed_bits = bit_c1 | bit_c2;

    long long omp_i;
    long long omp_n = (long long)eighth_dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        size_t t0 = (i & mask0) | ((i & ~mask0) << 1);
        size_t t1 = (t0 & mask1) | ((t0 & ~mask1) << 1);
        size_t t2 = (t1 & mask2) | ((t1 & ~mask2) << 1);

        size_t idx0 = t2 | fixed_bits;
        size_t idx1 = idx0 | bit_t;
        
        qc2_complex a0 = reg->amplitudes[idx0];
        qc2_complex a1 = reg->amplitudes[idx1];
        
        reg->amplitudes[idx0] = qc2_cscale(qc2_cadd(a0, a1), inv_sqrt_2);
        reg->amplitudes[idx1] = qc2_cscale(qc2_csub(a0, a1), inv_sqrt_2);
    }

    return 1;
}

int qc2_ccz(Qc2Register *reg, int control1, int control2, int target) {
    if (!reg) return 0;
    if (control1 < 0 || control2 < 0 || target < 0 ||
        control1 >= reg->n_qubits || control2 >= reg->n_qubits || target >= reg->n_qubits) return 0;
    if (control1 == control2 || control1 == target || control2 == target) return 0;

    #if defined(QC2_USE_OPENCL)
    if (reg->device_amplitudes) {
        return qc2_internal_apply_ccz_gate_opencl(reg, control1, control2, target);
    }
    #endif

    size_t dim = reg->dim;
    size_t eighth_dim = dim >> 3;

    int q_sorted[3] = {control1, control2, target};
    if (q_sorted[0] > q_sorted[1]) { int temp = q_sorted[0]; q_sorted[0] = q_sorted[1]; q_sorted[1] = temp; }
    if (q_sorted[1] > q_sorted[2]) { int temp = q_sorted[1]; q_sorted[1] = q_sorted[2]; q_sorted[2] = temp; }
    if (q_sorted[0] > q_sorted[1]) { int temp = q_sorted[0]; q_sorted[0] = q_sorted[1]; q_sorted[1] = temp; }

    int q0 = q_sorted[0];
    int q1 = q_sorted[1];
    int q2 = q_sorted[2];

    size_t mask0 = (1ULL << q0) - 1;
    size_t mask1 = (1ULL << q1) - 1;
    size_t mask2 = (1ULL << q2) - 1;

    size_t bit_c1 = 1ULL << control1;
    size_t bit_c2 = 1ULL << control2;
    size_t bit_t = 1ULL << target;
    size_t fixed_bits = bit_c1 | bit_c2 | bit_t;

    long long omp_i;
    long long omp_n = (long long)eighth_dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        size_t t0 = (i & mask0) | ((i & ~mask0) << 1);
        size_t t1 = (t0 & mask1) | ((t0 & ~mask1) << 1);
        size_t t2 = (t1 & mask2) | ((t1 & ~mask2) << 1);

        size_t idx = t2 | fixed_bits;
        reg->amplitudes[idx] = qc2_cneg(reg->amplitudes[idx]);
    }

    return 1;
}

int qc2_ccp(Qc2Register *reg, int control1, int control2, int target, qc2_float theta) {
    if (!reg || !isfinite(theta)) return 0;
    if (control1 < 0 || control2 < 0 || target < 0 ||
        control1 >= reg->n_qubits || control2 >= reg->n_qubits || target >= reg->n_qubits) return 0;
    if (control1 == control2 || control1 == target || control2 == target) return 0;

    qc2_complex phase = qc2_cmplx(qc2_internal_fast_cos(theta), qc2_internal_fast_sin(theta));

    #if defined(QC2_USE_OPENCL)
    if (reg->device_amplitudes) {
        return qc2_internal_apply_toffoli_gate_opencl(reg, control1, control2, target,
                                                      qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
                                                      qc2_cfrom_real(QC2_0_0), phase);
    }
    #endif

    size_t dim = reg->dim;
    size_t eighth_dim = dim >> 3;

    int q_sorted[3] = {control1, control2, target};
    if (q_sorted[0] > q_sorted[1]) { int temp = q_sorted[0]; q_sorted[0] = q_sorted[1]; q_sorted[1] = temp; }
    if (q_sorted[1] > q_sorted[2]) { int temp = q_sorted[1]; q_sorted[1] = q_sorted[2]; q_sorted[2] = temp; }
    if (q_sorted[0] > q_sorted[1]) { int temp = q_sorted[0]; q_sorted[0] = q_sorted[1]; q_sorted[1] = temp; }

    int q0 = q_sorted[0];
    int q1 = q_sorted[1];
    int q2 = q_sorted[2];

    size_t mask0 = (1ULL << q0) - 1;
    size_t mask1 = (1ULL << q1) - 1;
    size_t mask2 = (1ULL << q2) - 1;

    size_t bit_c1 = 1ULL << control1;
    size_t bit_c2 = 1ULL << control2;
    size_t bit_t = 1ULL << target;
    size_t fixed_bits = bit_c1 | bit_c2 | bit_t;

    long long omp_i;
    long long omp_n = (long long)eighth_dim;
    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel for
    #endif
    for (omp_i = 0; omp_i < omp_n; omp_i++) {
        size_t i = (size_t)omp_i;
        size_t t0 = (i & mask0) | ((i & ~mask0) << 1);
        size_t t1 = (t0 & mask1) | ((t0 & ~mask1) << 1);
        size_t t2 = (t1 & mask2) | ((t1 & ~mask2) << 1);

        size_t idx = t2 | fixed_bits;
        reg->amplitudes[idx] = qc2_cmul(phase, reg->amplitudes[idx]);
    }

    return 1;
}

int qc2_p(Qc2Register *reg, int target_qubit) {
    return qc2_phase(reg, target_qubit);
}

int qc2_cz_equiv(Qc2Register *reg, int control, int target) {
    return qc2_cz(reg, control, target);
}

int qc2_toffoli(Qc2Register *reg, int control1, int control2, int target) {
    return qc2_ccnot(reg, control1, control2, target);
}

int qc2_i(Qc2Register *reg, int target_qubit) {
    return qc2_identity(reg, target_qubit);
}

int qc2_swap_not(Qc2Register *reg, int target_qubit) {
    return qc2_sqrt_x(reg, target_qubit);
}

int qc2_sqrt_cx(Qc2Register *reg, int control, int target) {
    return qc2_sqrt_cnot(reg, control, target);
}

int qc2_cswap(Qc2Register *reg, int control, int target1, int target2) {
    return qc2_fredkin(reg, control, target1, target2);
}

int qc2_toffoli_gate(Qc2Register *reg, int control1, int control2, int target) {
    return qc2_ccnot(reg, control1, control2, target);
}

