// QC2
// This library is free software; you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
// This library is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
// You should have received a copy of the GNU Lesser General Public License along with this library; if not, see <https://www.gnu.org/licenses/>.
#ifndef QC2_INTERNAL_H
#define QC2_INTERNAL_H

#include "qc2.h"
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#if defined(_WIN32)
#include <malloc.h>
#endif
#if defined(QC2_USE_OPENMP)
#include <omp.h>
#endif

// -- Math Helpers --
static inline qc2_float qc2_cnorm2(qc2_complex z) {
    qc2_float re = QC2_CREAL(z);
    qc2_float im = QC2_CIMAG(z);
    return re * re + im * im;
}

#if defined(QC2_USE_TRIG_TABLES)
#define QC2_TRIG_TABLE_SIZE 360000

qc2_float qc2_internal_fast_sin(qc2_float theta);
qc2_float qc2_internal_fast_cos(qc2_float theta);
#else
#define qc2_internal_fast_sin QC2_SIN
#define qc2_internal_fast_cos QC2_COS
#endif

// -- OpenCL Internals --
#if defined(QC2_USE_OPENCL)
int qc2_internal_init_opencl(void);
void qc2_internal_cleanup_opencl(void);
void qc2_internal_sync_to_device(Qc2Register *reg);
void qc2_internal_sync_to_host(Qc2Register *reg);
int qc2_internal_apply_gate_opencl(Qc2Register *reg, int target,
                    qc2_complex u00, qc2_complex u01, qc2_complex u10, qc2_complex u11);
int qc2_internal_apply_controlled_gate_opencl(Qc2Register *reg, int control, int target,
                                qc2_complex u00, qc2_complex u01, qc2_complex u10, qc2_complex u11);
int qc2_internal_apply_toffoli_gate_opencl(Qc2Register *reg, int control1, int control2, int target,
                                qc2_complex u00, qc2_complex u01, qc2_complex u10, qc2_complex u11);
int qc2_internal_apply_fredkin_gate_opencl(Qc2Register *reg, int control, int target1, int target2);
int qc2_internal_apply_ccz_gate_opencl(Qc2Register *reg, int control1, int control2, int target);
int qc2_internal_apply_2q_unitary_opencl(Qc2Register *reg, int qubit1, int qubit2,
                                         qc2_complex u00, qc2_complex u01, qc2_complex u02, qc2_complex u03,
                                         qc2_complex u10, qc2_complex u11, qc2_complex u12, qc2_complex u13,
                                         qc2_complex u20, qc2_complex u21, qc2_complex u22, qc2_complex u23,
                                         qc2_complex u30, qc2_complex u31, qc2_complex u32, qc2_complex u33);
int qc2_internal_apply_swap_gate_opencl(Qc2Register *reg, int qubit1, int qubit2);
int qc2_internal_apply_iswap_gate_opencl(Qc2Register *reg, int qubit1, int qubit2);
int qc2_internal_collapse_measure_opencl(Qc2Register *reg, int target_qubit, int outcome, qc2_float norm_factor);
int qc2_internal_scale_state_opencl(Qc2Register *reg, qc2_float factor);
int qc2_internal_opencl_init_register(Qc2Register *reg);
void qc2_internal_opencl_free_register(Qc2Register *reg);
void qc2_internal_opencl_reset_register(Qc2Register *reg);
int qc2_internal_prob_bit_opencl(const Qc2Register *reg, int target_qubit, int bit_val, qc2_float *out_prob);
int qc2_internal_fidelity_opencl(const Qc2Register *reg1, const Qc2Register *reg2, qc2_float *out_fid);
#endif

#endif // QC2_INTERNAL_H
