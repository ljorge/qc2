// QC2
// This library is free software; you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
// This library is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
// You should have received a copy of the GNU Lesser General Public License along with this library; if not, see <https://www.gnu.org/licenses/>.
#include "qc2_internal.h"

#if defined(QC2_USE_OPENCL)
#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_ATOMICS__) && !defined(_MSC_VER)
#include <stdatomic.h>
static atomic_flag qc2_cl_spinlock = ATOMIC_FLAG_INIT;
static void qc2_cl_lock(void) {
    while (atomic_flag_test_and_set_explicit(&qc2_cl_spinlock, memory_order_acquire)) {}
}
static void qc2_cl_unlock(void) {
    atomic_flag_clear_explicit(&qc2_cl_spinlock, memory_order_release);
}
#elif defined(_MSC_VER)
#include <intrin.h>
static volatile long qc2_cl_spinlock = 0;
static void qc2_cl_lock(void) {
    while (_InterlockedExchange(&qc2_cl_spinlock, 1) != 0) {}
}
static void qc2_cl_unlock(void) {
    _InterlockedExchange(&qc2_cl_spinlock, 0);
}
#else
static void qc2_cl_lock(void) {}
static void qc2_cl_unlock(void) {}
#endif
// -- OpenCL Globals --
static cl_device_id cl_device = NULL;
static cl_context cl_ctx = NULL;
static cl_command_queue cl_queue = NULL;
static cl_program cl_prog = NULL;
static cl_kernel k_apply_gate = NULL;
static cl_kernel k_apply_controlled_gate = NULL;
static cl_kernel k_apply_toffoli_gate = NULL;
static cl_kernel k_apply_fredkin_gate = NULL;
static cl_kernel k_apply_ccz_gate = NULL;
static cl_kernel k_apply_2q_unitary = NULL;
static cl_kernel k_reduce_prob_bit = NULL;
static cl_kernel k_reduce_fidelity_dot = NULL;
static cl_kernel k_apply_swap_gate = NULL;
static cl_kernel k_apply_iswap_gate = NULL;
static cl_kernel k_collapse_measure_bit = NULL;
static cl_kernel k_scale_state = NULL;
static size_t k_prob_wg_size = 64;
static size_t k_fid_wg_size = 64;

#if defined(QC2_USE_DOUBLE)
typedef cl_double2 qc2_cl_complex;
#elif defined(QC2_USE_FLOAT)
typedef cl_float2 qc2_cl_complex;
#endif

static qc2_cl_complex qc2_to_cl_complex(qc2_complex z) {
    qc2_cl_complex out;
    out.s[0] = QC2_CREAL(z);
    out.s[1] = QC2_CIMAG(z);
    return out;
}

// -- Kernel Source --
static const char *CL_KERNEL_SOURCE_1 =
"// Complex multiplication helpers \n"
"inline qcomplex cmul(qcomplex a, qcomplex b) { \n"
"    return (qcomplex)(a.x*b.x - a.y*b.y, a.x*b.y + a.y*b.x); \n"
"} \n"
"inline qcomplex cadd(qcomplex a, qcomplex b) { \n"
"    return (qcomplex)(a.x+b.x, a.y+b.y); \n"
"} \n"
"\n"
"__kernel void apply_gate(__global qcomplex *state, \n"
"                         unsigned int target_qubit, \n"
"                         qreal u00_r, qreal u00_i, \n"
"                         qreal u01_r, qreal u01_i, \n"
"                         qreal u10_r, qreal u10_i, \n"
"                         qreal u11_r, qreal u11_i) \n"
"{ \n"
"    size_t i = get_global_id(0); \n"
"    size_t target_bit = 1UL << target_qubit; \n"
"    size_t mask_low = target_bit - 1; \n"
"    size_t mask_high = ~mask_low; \n"
"    // Insert 0 at target \n"
"    size_t idx0 = (i & mask_low) | ((i & mask_high) << 1); \n"
"    size_t idx1 = idx0 | target_bit; \n"
"    \n"
"    qcomplex a = state[idx0]; \n"
"    qcomplex b = state[idx1]; \n"
"    \n"
"    qcomplex u00 = (qcomplex)(u00_r, u00_i); \n"
"    qcomplex u01 = (qcomplex)(u01_r, u01_i); \n"
"    qcomplex u10 = (qcomplex)(u10_r, u10_i); \n"
"    qcomplex u11 = (qcomplex)(u11_r, u11_i); \n"
"    \n"
"    state[idx0] = cadd(cmul(u00, a), cmul(u01, b)); \n"
"    state[idx1] = cadd(cmul(u10, a), cmul(u11, b)); \n"
"} \n"
"\n";

static const char *CL_KERNEL_SOURCE_2 =
"__kernel void apply_controlled_gate(__global qcomplex *state, \n"
"                                    unsigned int control_qubit, \n"
"                                    unsigned int target_qubit, \n"
"                                    qreal u00_r, qreal u00_i, \n"
"                                    qreal u01_r, qreal u01_i, \n"
"                                    qreal u10_r, qreal u10_i, \n"
"                                    qreal u11_r, qreal u11_i) \n"
"{ \n"
"    size_t i = get_global_id(0); \n"
"    size_t target_bit = 1UL << target_qubit; \n"
"    size_t control_bit = 1UL << control_qubit; \n"
"    size_t mask_low = target_bit - 1; \n"
"    size_t mask_high = ~mask_low; \n"
"    \n"
"    size_t idx0 = (i & mask_low) | ((i & mask_high) << 1); \n"
"    \n"
"    if ((idx0 & control_bit) != 0) { \n"
"        size_t idx1 = idx0 | target_bit; \n"
"        qcomplex a = state[idx0]; \n"
"        qcomplex b = state[idx1]; \n"
"        \n"
"        qcomplex u00 = (qcomplex)(u00_r, u00_i); \n"
"        qcomplex u01 = (qcomplex)(u01_r, u01_i); \n"
"        qcomplex u10 = (qcomplex)(u10_r, u10_i); \n"
"        qcomplex u11 = (qcomplex)(u11_r, u11_i); \n"
"        \n"
"        state[idx0] = cadd(cmul(u00, a), cmul(u01, b)); \n"
"        state[idx1] = cadd(cmul(u10, a), cmul(u11, b)); \n"
"    } \n"
"} \n"
"\n";

static const char *CL_KERNEL_SOURCE_3 =
"__kernel void apply_toffoli_gate(__global qcomplex *state, \n"
"                                 unsigned int c1, unsigned int c2, \n"
"                                 unsigned int target, \n"
"                                 qreal u00_r, qreal u00_i, \n"
"                                 qreal u01_r, qreal u01_i, \n"
"                                 qreal u10_r, qreal u10_i, \n"
"                                 qreal u11_r, qreal u11_i) \n"
"{ \n"
"    size_t i = get_global_id(0); \n"
"    size_t t_bit = 1UL << target; \n"
"    size_t c1_bit = 1UL << c1; \n"
"    size_t c2_bit = 1UL << c2; \n"
"    size_t mask_low = t_bit - 1; \n"
"    size_t mask_high = ~mask_low; \n"
"    \n"
"    size_t idx0 = (i & mask_low) | ((i & mask_high) << 1); \n"
"    \n"
"    if ((idx0 & c1_bit) && (idx0 & c2_bit)) { \n"
"        size_t idx1 = idx0 | t_bit; \n"
"        qcomplex a = state[idx0]; \n"
"        qcomplex b = state[idx1]; \n"
"        \n"
"        qcomplex u00 = (qcomplex)(u00_r, u00_i); \n"
"        qcomplex u01 = (qcomplex)(u01_r, u01_i); \n"
"        qcomplex u10 = (qcomplex)(u10_r, u10_i); \n"
"        qcomplex u11 = (qcomplex)(u11_r, u11_i); \n"
"        \n"
"        state[idx0] = cadd(cmul(u00, a), cmul(u01, b)); \n"
"        state[idx1] = cadd(cmul(u10, a), cmul(u11, b)); \n"
"    } \n"
"} \n"
"\n";

static const char *CL_KERNEL_SOURCE_4 =
"__kernel void apply_fredkin_gate(__global qcomplex *state, \n"
"                                 unsigned int control, \n"
"                                 unsigned int target1, \n"
"                                 unsigned int target2) \n"
"{ \n"
"    size_t i = get_global_id(0); \n"
"    unsigned int min_t = (target1 < target2) ? target1 : target2; \n"
"    unsigned int max_t = (target1 > target2) ? target1 : target2; \n"
"    size_t c_bit = 1UL << control; \n"
"    size_t min_bit = 1UL << min_t; \n"
"    size_t max_bit = 1UL << max_t; \n"
"    size_t mask_low = min_bit - 1; \n"
"    size_t t1 = (i & mask_low) | ((i & ~mask_low) << 1); \n"
"    size_t idx_base = (t1 & (max_bit - 1)) | ((t1 & ~(max_bit - 1)) << 1); \n"
"    if ((idx_base & c_bit) != 0) { \n"
"        size_t idx01 = idx_base | min_bit; \n"
"        size_t idx10 = idx_base | max_bit; \n"
"        qcomplex tmp = state[idx01]; \n"
"        state[idx01] = state[idx10]; \n"
"        state[idx10] = tmp; \n"
"    } \n"
"} \n"
"\n";

static const char *CL_KERNEL_SOURCE_5 =
"__kernel void apply_ccz_gate(__global qcomplex *state, \n"
"                             unsigned int c1, \n"
"                             unsigned int c2, \n"
"                             unsigned int target) \n"
"{ \n"
"    size_t i = get_global_id(0); \n"
"    size_t c1_bit = 1UL << c1; \n"
"    size_t c2_bit = 1UL << c2; \n"
"    size_t t_bit = 1UL << target; \n"
"    size_t mask_low = t_bit - 1; \n"
"    size_t idx0 = (i & mask_low) | ((i & ~mask_low) << 1); \n"
"    if ((idx0 & c1_bit) && (idx0 & c2_bit)) { \n"
"        size_t idx1 = idx0 | t_bit; \n"
"        state[idx1] = (qcomplex)(-state[idx1].x, -state[idx1].y); \n"
"    } \n"
"} \n";

static const char *CL_KERNEL_SOURCE_6 =
"__kernel void apply_2q_unitary(__global qcomplex *state, \n"
"                               unsigned int q1, unsigned int q2, \n"
"                               qcomplex u00, qcomplex u01, qcomplex u02, qcomplex u03, \n"
"                               qcomplex u10, qcomplex u11, qcomplex u12, qcomplex u13, \n"
"                               qcomplex u20, qcomplex u21, qcomplex u22, qcomplex u23, \n"
"                               qcomplex u30, qcomplex u31, qcomplex u32, qcomplex u33) \n"
"{ \n"
"    size_t i = get_global_id(0); \n"
"    unsigned int min_q = (q1 < q2) ? q1 : q2; \n"
"    unsigned int max_q = (q1 > q2) ? q1 : q2; \n"
"    size_t min_bit = 1UL << min_q; \n"
"    size_t max_bit = 1UL << max_q; \n"
"    size_t mask_low = min_bit - 1; \n"
"    size_t bit_q1 = 1UL << q1; \n"
"    size_t bit_q2 = 1UL << q2; \n"
"    size_t t1 = (i & mask_low) | ((i & ~mask_low) << 1); \n"
"    size_t idx_base = (t1 & (max_bit - 1)) | ((t1 & ~(max_bit - 1)) << 1); \n"
"    size_t idx0 = idx_base; \n"
"    size_t idx1 = idx_base | bit_q2; \n"
"    size_t idx2 = idx_base | bit_q1; \n"
"    size_t idx3 = idx_base | bit_q1 | bit_q2; \n"
"    qcomplex a0 = state[idx0]; \n"
"    qcomplex a1 = state[idx1]; \n"
"    qcomplex a2 = state[idx2]; \n"
"    qcomplex a3 = state[idx3]; \n"
"    state[idx0] = cadd(cadd(cmul(u00, a0), cmul(u01, a1)), cadd(cmul(u02, a2), cmul(u03, a3))); \n"
"    state[idx1] = cadd(cadd(cmul(u10, a0), cmul(u11, a1)), cadd(cmul(u12, a2), cmul(u13, a3))); \n"
"    state[idx2] = cadd(cadd(cmul(u20, a0), cmul(u21, a1)), cadd(cmul(u22, a2), cmul(u23, a3))); \n"
"    state[idx3] = cadd(cadd(cmul(u30, a0), cmul(u31, a1)), cadd(cmul(u32, a2), cmul(u33, a3))); \n"
"} \n";

static const char *CL_KERNEL_SOURCE_7 =
"__kernel void reduce_prob_bit(__global const qcomplex *state, \n"
"                              ulong dim, \n"
"                              uint target_qubit, \n"
"                              uint bit_val, \n"
"                              __global qreal *partial_sums, \n"
"                              __local qreal *scratch) \n"
"{ \n"
"    size_t lid = get_local_id(0); \n"
"    size_t lsize = get_local_size(0); \n"
"    size_t gid = get_global_id(0); \n"
"    size_t gstride = get_global_size(0); \n"
"    ulong bit = (ulong)1 << target_qubit; \n"
"    qreal sum = (qreal)0; \n"
"    for (ulong i = (ulong)gid; i < dim; i += (ulong)gstride) { \n"
"        uint is_one = ((i & bit) != 0) ? 1u : 0u; \n"
"        if (is_one == bit_val) { \n"
"            qcomplex a = state[i]; \n"
"            sum += a.x * a.x + a.y * a.y; \n"
"        } \n"
"    } \n"
"    scratch[lid] = sum; \n"
"    barrier(CLK_LOCAL_MEM_FENCE); \n"
"    for (size_t offset = lsize >> 1; offset > 0; offset >>= 1) { \n"
"        if (lid < offset) { \n"
"            scratch[lid] += scratch[lid + offset]; \n"
"        } \n"
"        barrier(CLK_LOCAL_MEM_FENCE); \n"
"    } \n"
"    if (lid == 0) { \n"
"        partial_sums[get_group_id(0)] = scratch[0]; \n"
"    } \n"
"} \n"
"__kernel void reduce_fidelity_dot(__global const qcomplex *s1, \n"
"                                  __global const qcomplex *s2, \n"
"                                  ulong dim, \n"
"                                  __global qcomplex *partial_sums, \n"
"                                  __local qcomplex *scratch) \n"
"{ \n"
"    size_t lid = get_local_id(0); \n"
"    size_t lsize = get_local_size(0); \n"
"    size_t gid = get_global_id(0); \n"
"    size_t gstride = get_global_size(0); \n"
"    qreal sum_re = (qreal)0; \n"
"    qreal sum_im = (qreal)0; \n"
"    for (ulong i = (ulong)gid; i < dim; i += (ulong)gstride) { \n"
"        qcomplex a = s1[i]; \n"
"        qcomplex b = s2[i]; \n"
"        sum_re += a.x * b.x + a.y * b.y; \n"
"        sum_im += a.x * b.y - a.y * b.x; \n"
"    } \n"
"    scratch[lid] = (qcomplex)(sum_re, sum_im); \n"
"    barrier(CLK_LOCAL_MEM_FENCE); \n"
"    for (size_t offset = lsize >> 1; offset > 0; offset >>= 1) { \n"
"        if (lid < offset) { \n"
"            scratch[lid].x += scratch[lid + offset].x; \n"
"            scratch[lid].y += scratch[lid + offset].y; \n"
"        } \n"
"        barrier(CLK_LOCAL_MEM_FENCE); \n"
"    } \n"
"    if (lid == 0) { \n"
"        partial_sums[get_group_id(0)] = scratch[0]; \n"
"    } \n"
"} \n";

static const char *CL_KERNEL_SOURCE_8 =
"__kernel void apply_swap_gate(__global qcomplex *state, \n"
"                              unsigned int q1, \n"
"                              unsigned int q2) \n"
"{ \n"
"    size_t i = get_global_id(0); \n"
"    unsigned int min_q = (q1 < q2) ? q1 : q2; \n"
"    unsigned int max_q = (q1 > q2) ? q1 : q2; \n"
"    size_t min_bit = (size_t)1 << min_q; \n"
"    size_t max_bit = (size_t)1 << max_q; \n"
"    size_t mask_low = min_bit - 1; \n"
"    size_t t1 = (i & mask_low) | ((i & ~mask_low) << 1); \n"
"    size_t idx_base = (t1 & (max_bit - 1)) | ((t1 & ~(max_bit - 1)) << 1); \n"
"    size_t idxA = idx_base | max_bit; \n"
"    size_t idxB = idx_base | min_bit; \n"
"    qcomplex tmp = state[idxA]; \n"
"    state[idxA] = state[idxB]; \n"
"    state[idxB] = tmp; \n"
"} \n"
"__kernel void apply_iswap_gate(__global qcomplex *state, \n"
"                               unsigned int q1, \n"
"                               unsigned int q2) \n"
"{ \n"
"    size_t i = get_global_id(0); \n"
"    unsigned int min_q = (q1 < q2) ? q1 : q2; \n"
"    unsigned int max_q = (q1 > q2) ? q1 : q2; \n"
"    size_t min_bit = (size_t)1 << min_q; \n"
"    size_t max_bit = (size_t)1 << max_q; \n"
"    size_t mask_low = min_bit - 1; \n"
"    size_t t1 = (i & mask_low) | ((i & ~mask_low) << 1); \n"
"    size_t idx_base = (t1 & (max_bit - 1)) | ((t1 & ~(max_bit - 1)) << 1); \n"
"    size_t idx01 = idx_base | min_bit; \n"
"    size_t idx10 = idx_base | max_bit; \n"
"    qcomplex a01 = state[idx01]; \n"
"    qcomplex a10 = state[idx10]; \n"
"    state[idx01] = (qcomplex)(-a10.y, a10.x); \n"
"    state[idx10] = (qcomplex)(-a01.y, a01.x); \n"
"} \n"
"__kernel void collapse_measure_bit(__global qcomplex *state, \n"
"                                   ulong dim, \n"
"                                   uint target_qubit, \n"
"                                   uint outcome, \n"
"                                   qreal norm_factor) \n"
"{ \n"
"    ulong i = (ulong)get_global_id(0); \n"
"    if (i >= dim) return; \n"
"    ulong bit = (ulong)1 << target_qubit; \n"
"    uint is_one = ((i & bit) != 0) ? 1u : 0u; \n"
"    if (is_one == outcome) { \n"
"        qcomplex a = state[i]; \n"
"        state[i] = (qcomplex)(a.x * norm_factor, a.y * norm_factor); \n"
"    } else { \n"
"        state[i] = (qcomplex)((qreal)0, (qreal)0); \n"
"    } \n"
"} \n"
"__kernel void scale_state(__global qcomplex *state, \n"
"                          ulong dim, \n"
"                          qreal factor) \n"
"{ \n"
"    ulong i = (ulong)get_global_id(0); \n"
"    if (i >= dim) return; \n"
"    qcomplex a = state[i]; \n"
"    state[i] = (qcomplex)(a.x * factor, a.y * factor); \n"
"} \n";

#if defined(QC2_USE_DOUBLE)
static const char *CACHE_FILENAME = "qc2_kernel_cache_double.bin";
#elif defined(QC2_USE_FLOAT)
static const char *CACHE_FILENAME = "qc2_kernel_cache_float.bin";
#else
static const char *CACHE_FILENAME = "qc2_kernel_cache.bin";
#endif

#define QC2_CACHE_MAGIC   0x51433243u
#define QC2_CACHE_VERSION 3u

typedef struct {
    uint32_t magic;
    uint32_t version;
    uint64_t hash;
} Qc2CacheHeader;

static uint64_t fnv1a_update(uint64_t h, const void *data, size_t len) {
    const unsigned char *bytes = (const unsigned char *)data;
    for (size_t i = 0; i < len; i++) {
        h ^= (uint64_t)bytes[i];
        h *= 1099511628211ULL;
    }
    return h;
}

static uint64_t compute_kernel_cache_hash(cl_device_id device, const char *header) {
    uint64_t h = 14695981039346656037ULL;
    h = fnv1a_update(h, header, strlen(header) + 1);
    h = fnv1a_update(h, CL_KERNEL_SOURCE_1, strlen(CL_KERNEL_SOURCE_1) + 1);
    h = fnv1a_update(h, CL_KERNEL_SOURCE_2, strlen(CL_KERNEL_SOURCE_2) + 1);
    h = fnv1a_update(h, CL_KERNEL_SOURCE_3, strlen(CL_KERNEL_SOURCE_3) + 1);
    h = fnv1a_update(h, CL_KERNEL_SOURCE_4, strlen(CL_KERNEL_SOURCE_4) + 1);
    h = fnv1a_update(h, CL_KERNEL_SOURCE_5, strlen(CL_KERNEL_SOURCE_5) + 1);
    h = fnv1a_update(h, CL_KERNEL_SOURCE_6, strlen(CL_KERNEL_SOURCE_6) + 1);
    h = fnv1a_update(h, CL_KERNEL_SOURCE_7, strlen(CL_KERNEL_SOURCE_7) + 1);
    h = fnv1a_update(h, CL_KERNEL_SOURCE_8, strlen(CL_KERNEL_SOURCE_8) + 1);

    char dev_info[256];
    size_t info_len = 0;
    if (clGetDeviceInfo(device, CL_DEVICE_NAME, sizeof(dev_info), dev_info, &info_len) == CL_SUCCESS && info_len > 0) {
        h = fnv1a_update(h, dev_info, info_len);
    }
    info_len = 0;
    if (clGetDeviceInfo(device, CL_DRIVER_VERSION, sizeof(dev_info), dev_info, &info_len) == CL_SUCCESS && info_len > 0) {
        h = fnv1a_update(h, dev_info, info_len);
    }
    return h;
}

static const char* get_precision_kernel_header(void) {
    #if defined(QC2_USE_DOUBLE)
        return "#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n"
               "typedef double qreal;\n"
               "typedef double2 qcomplex;\n";
    #elif defined(QC2_USE_FLOAT)
        return "typedef float qreal;\n"
               "typedef float2 qcomplex;\n";
    #else
        #error "Precision not defined."
    #endif
}

static int save_program_binary(cl_program prog, const char *filename, uint64_t expected_hash) {
    cl_uint num_devices = 0;
    if (clGetProgramInfo(prog, CL_PROGRAM_NUM_DEVICES, sizeof(cl_uint), &num_devices, NULL) != CL_SUCCESS ||
        num_devices == 0) {
        return 0;
    }

    size_t *sizes = calloc(num_devices, sizeof(size_t));
    if (!sizes) return 0;

    if (clGetProgramInfo(prog, CL_PROGRAM_BINARY_SIZES, sizeof(size_t) * num_devices, sizes, NULL) != CL_SUCCESS ||
        sizes[0] == 0) {
        free(sizes);
        return 0;
    }

    unsigned char **binaries = calloc(num_devices, sizeof(unsigned char*));
    if (!binaries) {
        free(sizes);
        return 0;
    }

    int alloc_ok = 1;
    for (cl_uint i = 0; i < num_devices; i++) {
        if (sizes[i] > 0) {
            binaries[i] = malloc(sizes[i]);
            if (!binaries[i]) {
                alloc_ok = 0;
                break;
            }
        }
    }

    int saved = 0;
    if (alloc_ok &&
        clGetProgramInfo(prog, CL_PROGRAM_BINARIES, sizeof(unsigned char*) * num_devices, binaries, NULL) == CL_SUCCESS &&
        binaries[0] != NULL) {
        FILE *fp = fopen(filename, "wb");
        if (fp) {
            Qc2CacheHeader hdr;
            hdr.magic = QC2_CACHE_MAGIC;
            hdr.version = QC2_CACHE_VERSION;
            hdr.hash = expected_hash;
            if (fwrite(&hdr, sizeof(hdr), 1, fp) == 1 &&
                fwrite(binaries[0], 1, sizes[0], fp) == sizes[0]) {
                saved = 1;
            }
            if (fclose(fp) != 0) saved = 0;
        }
    }

    for (cl_uint i = 0; i < num_devices; i++) free(binaries[i]);
    free(binaries);
    free(sizes);
    return saved;
}

static unsigned char* load_program_binary(const char *filename, size_t *size, uint64_t expected_hash) {
    FILE *fp = fopen(filename, "rb");
    if (!fp) return NULL;

    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return NULL;
    }
    long pos = ftell(fp);
    if (pos <= (long)sizeof(Qc2CacheHeader)) {
        fclose(fp);
        return NULL;
    }
    if (fseek(fp, 0, SEEK_SET) != 0) {
        fclose(fp);
        return NULL;
    }

    Qc2CacheHeader hdr;
    if (fread(&hdr, sizeof(hdr), 1, fp) != 1 ||
        hdr.magic != QC2_CACHE_MAGIC ||
        hdr.version != QC2_CACHE_VERSION ||
        hdr.hash != expected_hash) {
        fclose(fp);
        return NULL;
    }

    size_t payload_size = (size_t)pos - sizeof(Qc2CacheHeader);
    unsigned char *binary = malloc(payload_size);
    if (!binary) {
        fclose(fp);
        return NULL;
    }
    if (fread(binary, 1, payload_size, fp) != payload_size) {
        free(binary);
        fclose(fp);
        return NULL;
    }
    fclose(fp);
    *size = payload_size;
    return binary;
}

/**
 * @brief Initializes OpenCL context, queue, and program.
 *
 * Compiles the kernels.
 *
 * @return 1 on success, 0 on failure.
 */
int qc2_internal_init_opencl(void) {
    if (cl_ctx) return 1;

    cl_int err;
    cl_uint num_platforms;
    err = clGetPlatformIDs(0, NULL, &num_platforms);
    if (err != CL_SUCCESS || num_platforms == 0) return 0;

    cl_platform_id platform;
    err = clGetPlatformIDs(1, &platform, NULL);
    if (err != CL_SUCCESS) return 0;

    cl_device_id device;
    err = clGetDeviceIDs(platform, CL_DEVICE_TYPE_GPU, 1, &device, NULL);
    if (err != CL_SUCCESS) {
        err = clGetDeviceIDs(platform, CL_DEVICE_TYPE_CPU, 1, &device, NULL);
        if (err != CL_SUCCESS) return 0;
    }

    cl_ctx = clCreateContext(NULL, 1, &device, NULL, NULL, &err);
    if (!cl_ctx) return 0;

    #if defined(CL_TARGET_OPENCL_VERSION) && (CL_TARGET_OPENCL_VERSION >= 200)
        cl_queue_properties properties[] = {0};
        cl_queue = clCreateCommandQueueWithProperties(cl_ctx, device, properties, &err);
    #else
        #pragma GCC diagnostic push
        #pragma GCC diagnostic ignored "-Wdeprecated-declarations"
        cl_queue = clCreateCommandQueue(cl_ctx, device, 0, &err);
        #pragma GCC diagnostic pop
    #endif

    if (!cl_queue) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    // Compute content + device/driver hash for cache validation
    const char *header = get_precision_kernel_header();
    uint64_t cache_hash = compute_kernel_cache_hash(device, header);

    // Try loading verified binary
    size_t bin_size = 0;
    unsigned char *bin = load_program_binary(CACHE_FILENAME, &bin_size, cache_hash);

    int built_from_source = 0;

    if (bin) {
        cl_int binary_status = CL_SUCCESS;
        cl_prog = clCreateProgramWithBinary(cl_ctx, 1, &device, &bin_size, (const unsigned char**)&bin, &binary_status, &err);
        free(bin);

        if (err == CL_SUCCESS && binary_status == CL_SUCCESS) {
            err = clBuildProgram(cl_prog, 1, &device, NULL, NULL, NULL);
            if (err != CL_SUCCESS) {
                 // Binary load failed (e.g. driver change), fallback to source
                clReleaseProgram(cl_prog);
                cl_prog = NULL;
            }
        } else {
            if (cl_prog) clReleaseProgram(cl_prog);
            cl_prog = NULL;
        }
    }

    if (!cl_prog) {
        const char *sources[] = {
            header, 
            CL_KERNEL_SOURCE_1, 
            CL_KERNEL_SOURCE_2, 
            CL_KERNEL_SOURCE_3, 
            CL_KERNEL_SOURCE_4, 
            CL_KERNEL_SOURCE_5,
            CL_KERNEL_SOURCE_6,
            CL_KERNEL_SOURCE_7,
            CL_KERNEL_SOURCE_8
        };
        cl_prog = clCreateProgramWithSource(cl_ctx, 9, sources, NULL, &err);
        if (!cl_prog) {
            qc2_internal_cleanup_opencl();
            return 0;
        }

        err = clBuildProgram(cl_prog, 1, &device, NULL, NULL, NULL);
        if (err != CL_SUCCESS) {
            size_t len = 0;
            if (clGetProgramBuildInfo(cl_prog, device, CL_PROGRAM_BUILD_LOG, 0, NULL, &len) == CL_SUCCESS && len > 0) {
                char *log = malloc(len);
                if (log) {
                    if (clGetProgramBuildInfo(cl_prog, device, CL_PROGRAM_BUILD_LOG, len, log, NULL) == CL_SUCCESS) {
                        fprintf(stderr, "OpenCL Build Error:\n%s\n", log);
                    }
                    free(log);
                }
            }
            qc2_internal_cleanup_opencl();
            return 0;
        }
        built_from_source = 1;
    }

    if (built_from_source) {
        save_program_binary(cl_prog, CACHE_FILENAME, cache_hash);
    }

    k_apply_gate = clCreateKernel(cl_prog, "apply_gate", &err);
    if (!k_apply_gate) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_apply_controlled_gate = clCreateKernel(cl_prog, "apply_controlled_gate", &err);
    if (!k_apply_controlled_gate) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_apply_toffoli_gate = clCreateKernel(cl_prog, "apply_toffoli_gate", &err);
    if (!k_apply_toffoli_gate) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_apply_fredkin_gate = clCreateKernel(cl_prog, "apply_fredkin_gate", &err);
    if (!k_apply_fredkin_gate) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_apply_ccz_gate = clCreateKernel(cl_prog, "apply_ccz_gate", &err);
    if (!k_apply_ccz_gate) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_apply_2q_unitary = clCreateKernel(cl_prog, "apply_2q_unitary", &err);
    if (!k_apply_2q_unitary) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_reduce_prob_bit = clCreateKernel(cl_prog, "reduce_prob_bit", &err);
    if (!k_reduce_prob_bit) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_reduce_fidelity_dot = clCreateKernel(cl_prog, "reduce_fidelity_dot", &err);
    if (!k_reduce_fidelity_dot) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_apply_swap_gate = clCreateKernel(cl_prog, "apply_swap_gate", &err);
    if (!k_apply_swap_gate) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_apply_iswap_gate = clCreateKernel(cl_prog, "apply_iswap_gate", &err);
    if (!k_apply_iswap_gate) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_collapse_measure_bit = clCreateKernel(cl_prog, "collapse_measure_bit", &err);
    if (!k_collapse_measure_bit) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    k_scale_state = clCreateKernel(cl_prog, "scale_state", &err);
    if (!k_scale_state) {
        qc2_internal_cleanup_opencl();
        return 0;
    }

    cl_device = device;
    k_prob_wg_size = 64;
    k_fid_wg_size = 64;
    size_t max_wg = 0;
    if (clGetKernelWorkGroupInfo(k_reduce_prob_bit, device, CL_KERNEL_WORK_GROUP_SIZE, sizeof(max_wg), &max_wg, NULL) == CL_SUCCESS && max_wg > 0) {
        size_t cap = (max_wg > 256) ? 256 : max_wg;
        size_t p2 = 1;
        while (p2 * 2 <= cap) p2 *= 2;
        k_prob_wg_size = p2;
    }
    max_wg = 0;
    if (clGetKernelWorkGroupInfo(k_reduce_fidelity_dot, device, CL_KERNEL_WORK_GROUP_SIZE, sizeof(max_wg), &max_wg, NULL) == CL_SUCCESS && max_wg > 0) {
        size_t cap = (max_wg > 256) ? 256 : max_wg;
        size_t p2 = 1;
        while (p2 * 2 <= cap) p2 *= 2;
        k_fid_wg_size = p2;
    }

    return 1;
}

/**
 * @brief Releases OpenCL resources.
 */
void qc2_internal_cleanup_opencl(void) {
    qc2_cl_lock();
    if (cl_queue) clFinish(cl_queue);
    if (k_apply_gate) clReleaseKernel(k_apply_gate);
    if (k_apply_controlled_gate) clReleaseKernel(k_apply_controlled_gate);
    if (k_apply_toffoli_gate) clReleaseKernel(k_apply_toffoli_gate);
    if (k_apply_fredkin_gate) clReleaseKernel(k_apply_fredkin_gate);
    if (k_apply_ccz_gate) clReleaseKernel(k_apply_ccz_gate);
    if (k_apply_2q_unitary) clReleaseKernel(k_apply_2q_unitary);
    if (k_reduce_prob_bit) clReleaseKernel(k_reduce_prob_bit);
    if (k_reduce_fidelity_dot) clReleaseKernel(k_reduce_fidelity_dot);
    if (k_apply_swap_gate) clReleaseKernel(k_apply_swap_gate);
    if (k_apply_iswap_gate) clReleaseKernel(k_apply_iswap_gate);
    if (k_collapse_measure_bit) clReleaseKernel(k_collapse_measure_bit);
    if (k_scale_state) clReleaseKernel(k_scale_state);
    if (cl_prog) clReleaseProgram(cl_prog);
    if (cl_queue) clReleaseCommandQueue(cl_queue);
    if (cl_ctx) clReleaseContext(cl_ctx);

    cl_device = NULL;
    cl_ctx = NULL;
    cl_queue = NULL;
    cl_prog = NULL;
    k_apply_gate = NULL;
    k_apply_controlled_gate = NULL;
    k_apply_toffoli_gate = NULL;
    k_apply_fredkin_gate = NULL;
    k_apply_ccz_gate = NULL;
    k_apply_2q_unitary = NULL;
    k_reduce_prob_bit = NULL;
    k_reduce_fidelity_dot = NULL;
    k_apply_swap_gate = NULL;
    k_apply_iswap_gate = NULL;
    k_collapse_measure_bit = NULL;
    k_scale_state = NULL;
    k_prob_wg_size = 64;
    k_fid_wg_size = 64;
    qc2_cl_unlock();
}

/**
 * @brief Computes device buffer from host amplitudes.
 *
 * @param reg Qc2Register
 */
void qc2_internal_sync_to_device(Qc2Register *reg) {
    if (!reg || !reg->device_amplitudes || !cl_queue) return;
    if (clEnqueueWriteBuffer(cl_queue, reg->device_amplitudes, CL_TRUE, 0, reg->dim * sizeof(qc2_complex), reg->amplitudes, 0, NULL, NULL) == CL_SUCCESS) {
        reg->device_dirty = 0;
    }
}

/**
 * @brief Copies device amplitudes back to host.
 *
 * Only performs copy if device memory is marked dirty.
 *
 * @param reg Qc2Register
 */
void qc2_internal_sync_to_host(Qc2Register *reg) {
    if (!reg || !reg->device_amplitudes || !cl_queue) return;
    if (!reg->device_dirty) return;
    if (clEnqueueReadBuffer(cl_queue, reg->device_amplitudes, CL_TRUE, 0, reg->dim * sizeof(qc2_complex), reg->amplitudes, 0, NULL, NULL) == CL_SUCCESS) {
        reg->device_dirty = 0;
    }
}

/**
 * @brief Allocates and initializes OpenCL buffer for a register.
 *
 * @param reg Qc2Register
 * @return 1 on success, 0 on failure.
 */
int qc2_internal_opencl_init_register(Qc2Register *reg) {
    if (!reg || !cl_ctx || !cl_queue) return 0;
    cl_int err;
    reg->device_amplitudes = clCreateBuffer(cl_ctx, CL_MEM_READ_WRITE, reg->dim * sizeof(qc2_complex), NULL, &err);
    if (err != CL_SUCCESS) return 0;

    reg->device_dirty = 0;

    // Initialize with zeros or default pattern
    qc2_complex zero_pattern = qc2_cmplx(QC2_0_0, QC2_0_0);
    if (CL_TARGET_OPENCL_VERSION >= 120) {
        err = clEnqueueFillBuffer(cl_queue, reg->device_amplitudes, &zero_pattern, sizeof(qc2_complex), 0, reg->dim * sizeof(qc2_complex), 0, NULL, NULL);
    } else {
        qc2_internal_sync_to_device(reg); // Fallback
        return 1;
    }

    if (err != CL_SUCCESS) {
        qc2_internal_sync_to_device(reg);
    } else {
        // Set first element to 1.0 (since we assume reg->amplitudes[0] is 1.0)
        qc2_complex initial_state = reg->amplitudes[0];
        if (clEnqueueWriteBuffer(cl_queue, reg->device_amplitudes, CL_TRUE, 0, sizeof(qc2_complex), &initial_state, 0, NULL, NULL) != CL_SUCCESS) {
            qc2_internal_sync_to_device(reg);
        }
    }
    return 1;
}

/**
 * @brief Frees OpenCL buffer for a register.
 *
 * @param reg Qc2Register
 */
void qc2_internal_opencl_free_register(Qc2Register *reg) {
    if (reg && reg->device_amplitudes) {
        qc2_cl_lock();
        if (cl_queue && reg->device_dirty) clFinish(cl_queue);
        clReleaseMemObject(reg->device_amplitudes);
        qc2_cl_unlock();
        reg->device_amplitudes = NULL;
    }
}

/**
 * @brief Resets OpenCL buffer to |0...0>.
 *
 * @param reg Qc2Register
 */
void qc2_internal_opencl_reset_register(Qc2Register *reg) {
    if (!reg || !reg->device_amplitudes || !cl_queue) return;
    cl_int err;
    qc2_complex zero_pattern = qc2_cmplx(QC2_0_0, QC2_0_0);

    if (CL_TARGET_OPENCL_VERSION >= 120) {
        err = clEnqueueFillBuffer(cl_queue, reg->device_amplitudes, &zero_pattern, sizeof(qc2_complex), 0, reg->dim * sizeof(qc2_complex), 0, NULL, NULL);
    } else {
        qc2_internal_sync_to_device(reg);
        return;
    }

    if (err != CL_SUCCESS) {
        qc2_internal_sync_to_device(reg);
    } else {
        qc2_complex initial_state = reg->amplitudes[0];
        if (clEnqueueWriteBuffer(cl_queue, reg->device_amplitudes, CL_TRUE, 0, sizeof(qc2_complex), &initial_state, 0, NULL, NULL) == CL_SUCCESS) {
            reg->device_dirty = 0;
        } else {
            qc2_internal_sync_to_device(reg);
        }
    }
}

/**
 * @brief Enqueues the single qubit gate kernel.
 *
 * @param reg Qc2Register
 * @param target Target qubit
 * @param u00 Matrix element
 * @param u01 Matrix element
 * @param u10 Matrix element
 * @param u11 Matrix element
 * @return 1 on success, 0 on failure.
 */
int qc2_internal_apply_gate_opencl(Qc2Register *reg, int target,
                        qc2_complex u00, qc2_complex u01, qc2_complex u10, qc2_complex u11) {
    if (!reg || !reg->device_amplitudes || !cl_queue || !k_apply_gate) return 0;

    cl_int err = CL_SUCCESS;
    qc2_float args[8] = {
        QC2_CREAL(u00), QC2_CIMAG(u00),
        QC2_CREAL(u01), QC2_CIMAG(u01),
        QC2_CREAL(u10), QC2_CIMAG(u10),
        QC2_CREAL(u11), QC2_CIMAG(u11)
    };

    unsigned int target_arg = (unsigned int)target;

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_apply_gate, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_apply_gate, arg_idx++, sizeof(unsigned int), &target_arg);
    for (int i = 0; i < 8; i++) {
        err |= clSetKernelArg(k_apply_gate, arg_idx++, sizeof(qc2_float), &args[i]);
    }
    if (err == CL_SUCCESS) {
        size_t global_work_size = reg->dim / 2;
        err = clEnqueueNDRangeKernel(cl_queue, k_apply_gate, 1, NULL, &global_work_size, NULL, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) return 0;
    reg->device_dirty = 1;
    return 1;
}

/**
 * @brief Enqueues the controlled gate kernel.
 *
 * @param reg Qc2Register
 * @param control Control qubit
 * @param target Target qubit
 * @param u00 Matrix element
 * @param u01 Matrix element
 * @param u10 Matrix element
 * @param u11 Matrix element
 * @return 1 on success, 0 on failure.
 */
int qc2_internal_apply_controlled_gate_opencl(Qc2Register *reg, int control, int target,
                                qc2_complex u00, qc2_complex u01, qc2_complex u10, qc2_complex u11) {
    if (!reg || !reg->device_amplitudes || !cl_queue || !k_apply_controlled_gate) return 0;

    cl_int err = CL_SUCCESS;
    qc2_float args[8] = {
        QC2_CREAL(u00), QC2_CIMAG(u00),
        QC2_CREAL(u01), QC2_CIMAG(u01),
        QC2_CREAL(u10), QC2_CIMAG(u10),
        QC2_CREAL(u11), QC2_CIMAG(u11)
    };

    unsigned int control_arg = (unsigned int)control;
    unsigned int target_arg = (unsigned int)target;

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_apply_controlled_gate, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_apply_controlled_gate, arg_idx++, sizeof(unsigned int), &control_arg);
    err |= clSetKernelArg(k_apply_controlled_gate, arg_idx++, sizeof(unsigned int), &target_arg);
    for (int i = 0; i < 8; i++) {
        err |= clSetKernelArg(k_apply_controlled_gate, arg_idx++, sizeof(qc2_float), &args[i]);
    }
    if (err == CL_SUCCESS) {
        size_t global_work_size = reg->dim / 2;
        err = clEnqueueNDRangeKernel(cl_queue, k_apply_controlled_gate, 1, NULL, &global_work_size, NULL, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) return 0;
    reg->device_dirty = 1;
    return 1;
}

/**
 * @brief Enqueues the Toffoli (doubly controlled 2x2) gate kernel.
 *
 * @param reg Qc2Register
 * @param control1 First control qubit index
 * @param control2 Second control qubit index
 * @param target Target qubit index
 * @param u00 Matrix element (0,0)
 * @param u01 Matrix element (0,1)
 * @param u10 Matrix element (1,0)
 * @param u11 Matrix element (1,1)
 * @return 1 on success, 0 on failure.
 */
int qc2_internal_apply_toffoli_gate_opencl(Qc2Register *reg, int control1, int control2, int target,
                                qc2_complex u00, qc2_complex u01, qc2_complex u10, qc2_complex u11) {
    if (!reg || !reg->device_amplitudes || !cl_queue || !k_apply_toffoli_gate) return 0;

    cl_int err = CL_SUCCESS;
    qc2_float args[8] = {
        QC2_CREAL(u00), QC2_CIMAG(u00),
        QC2_CREAL(u01), QC2_CIMAG(u01),
        QC2_CREAL(u10), QC2_CIMAG(u10),
        QC2_CREAL(u11), QC2_CIMAG(u11)
    };

    unsigned int c1_arg = (unsigned int)control1;
    unsigned int c2_arg = (unsigned int)control2;
    unsigned int t_arg = (unsigned int)target;

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_apply_toffoli_gate, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_apply_toffoli_gate, arg_idx++, sizeof(unsigned int), &c1_arg);
    err |= clSetKernelArg(k_apply_toffoli_gate, arg_idx++, sizeof(unsigned int), &c2_arg);
    err |= clSetKernelArg(k_apply_toffoli_gate, arg_idx++, sizeof(unsigned int), &t_arg);
    for (int i = 0; i < 8; i++) {
        err |= clSetKernelArg(k_apply_toffoli_gate, arg_idx++, sizeof(qc2_float), &args[i]);
    }
    if (err == CL_SUCCESS) {
        size_t global_work_size = reg->dim / 2;
        err = clEnqueueNDRangeKernel(cl_queue, k_apply_toffoli_gate, 1, NULL, &global_work_size, NULL, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) return 0;
    reg->device_dirty = 1;
    return 1;
}

/**
 * @brief Enqueues the Fredkin (CSWAP) gate kernel.
 *
 * @param reg Qc2Register
 * @param control Control qubit index
 * @param target1 First target qubit index
 * @param target2 Second target qubit index
 * @return 1 on success, 0 on failure.
 */
int qc2_internal_apply_fredkin_gate_opencl(Qc2Register *reg, int control, int target1, int target2) {
    if (!reg || !reg->device_amplitudes || !cl_queue || !k_apply_fredkin_gate) return 0;

    cl_int err = CL_SUCCESS;
    unsigned int c_arg = (unsigned int)control;
    unsigned int t1_arg = (unsigned int)target1;
    unsigned int t2_arg = (unsigned int)target2;

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_apply_fredkin_gate, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_apply_fredkin_gate, arg_idx++, sizeof(unsigned int), &c_arg);
    err |= clSetKernelArg(k_apply_fredkin_gate, arg_idx++, sizeof(unsigned int), &t1_arg);
    err |= clSetKernelArg(k_apply_fredkin_gate, arg_idx++, sizeof(unsigned int), &t2_arg);
    if (err == CL_SUCCESS) {
        size_t global_work_size = reg->dim / 4;
        err = clEnqueueNDRangeKernel(cl_queue, k_apply_fredkin_gate, 1, NULL, &global_work_size, NULL, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) return 0;
    reg->device_dirty = 1;
    return 1;
}

/**
 * @brief Enqueues the CCZ (doubly controlled Pauli-Z) gate kernel.
 *
 * @param reg Qc2Register
 * @param control1 First control qubit index
 * @param control2 Second control qubit index
 * @param target Target qubit index
 * @return 1 on success, 0 on failure.
 */
int qc2_internal_apply_ccz_gate_opencl(Qc2Register *reg, int control1, int control2, int target) {
    if (!reg || !reg->device_amplitudes || !cl_queue || !k_apply_ccz_gate) return 0;

    cl_int err = CL_SUCCESS;
    unsigned int c1_arg = (unsigned int)control1;
    unsigned int c2_arg = (unsigned int)control2;
    unsigned int t_arg = (unsigned int)target;

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_apply_ccz_gate, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_apply_ccz_gate, arg_idx++, sizeof(unsigned int), &c1_arg);
    err |= clSetKernelArg(k_apply_ccz_gate, arg_idx++, sizeof(unsigned int), &c2_arg);
    err |= clSetKernelArg(k_apply_ccz_gate, arg_idx++, sizeof(unsigned int), &t_arg);
    if (err == CL_SUCCESS) {
        size_t global_work_size = reg->dim / 2;
        err = clEnqueueNDRangeKernel(cl_queue, k_apply_ccz_gate, 1, NULL, &global_work_size, NULL, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) return 0;
    reg->device_dirty = 1;
    return 1;
}

/**
 * @brief Enqueues an arbitrary 4x4 2-qubit unitary gate kernel.
 *
 * Basis ordering matches @c |qubit1,qubit2> ( @c qubit1 is the MSB and
 * @c qubit2 is the LSB).
 *
 * @param reg Qc2Register
 * @param qubit1 First qubit index (MSB)
 * @param qubit2 Second qubit index (LSB)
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
int qc2_internal_apply_2q_unitary_opencl(Qc2Register *reg, int qubit1, int qubit2,
                                         qc2_complex u00, qc2_complex u01, qc2_complex u02, qc2_complex u03,
                                         qc2_complex u10, qc2_complex u11, qc2_complex u12, qc2_complex u13,
                                         qc2_complex u20, qc2_complex u21, qc2_complex u22, qc2_complex u23,
                                         qc2_complex u30, qc2_complex u31, qc2_complex u32, qc2_complex u33) {
    if (!reg || !reg->device_amplitudes || !cl_queue || !k_apply_2q_unitary) return 0;
    if (reg->n_qubits < 2 || reg->dim < 4 || qubit1 == qubit2) return 0;
    if (qubit1 < 0 || qubit2 < 0 || qubit1 >= reg->n_qubits || qubit2 >= reg->n_qubits) return 0;

    cl_int err = CL_SUCCESS;
    cl_uint q1_arg = (cl_uint)qubit1;
    cl_uint q2_arg = (cl_uint)qubit2;
    qc2_cl_complex m[16] = {
        qc2_to_cl_complex(u00), qc2_to_cl_complex(u01), qc2_to_cl_complex(u02), qc2_to_cl_complex(u03),
        qc2_to_cl_complex(u10), qc2_to_cl_complex(u11), qc2_to_cl_complex(u12), qc2_to_cl_complex(u13),
        qc2_to_cl_complex(u20), qc2_to_cl_complex(u21), qc2_to_cl_complex(u22), qc2_to_cl_complex(u23),
        qc2_to_cl_complex(u30), qc2_to_cl_complex(u31), qc2_to_cl_complex(u32), qc2_to_cl_complex(u33)
    };

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_apply_2q_unitary, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_apply_2q_unitary, arg_idx++, sizeof(cl_uint), &q1_arg);
    err |= clSetKernelArg(k_apply_2q_unitary, arg_idx++, sizeof(cl_uint), &q2_arg);
    for (int i = 0; i < 16; i++) {
        err |= clSetKernelArg(k_apply_2q_unitary, arg_idx++, sizeof(qc2_cl_complex), &m[i]);
    }
    if (err == CL_SUCCESS) {
        size_t global_work_size = reg->dim >> 2;
        err = clEnqueueNDRangeKernel(cl_queue, k_apply_2q_unitary, 1, NULL, &global_work_size, NULL, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) return 0;
    reg->device_dirty = 1;
    return 1;
}

/**
 * @brief Computes P(qubit == bit_val) on the OpenCL device using work-group reduction.
 *
 * Only transfers up to 256 partial sums back to the host instead of the full state vector.
 *
 * @param reg Qc2Register
 * @param target_qubit Target qubit index
 * @param bit_val Basis value to sum (0 or 1)
 * @param out_prob Output pointer for the computed probability
 * @return 1 on success, 0 on failure.
 */
int qc2_internal_prob_bit_opencl(const Qc2Register *reg, int target_qubit, int bit_val, qc2_float *out_prob) {
    if (!reg || !reg->device_amplitudes || !cl_ctx || !cl_queue || !cl_device || !k_reduce_prob_bit || !out_prob) {
        return 0;
    }

    size_t lsize = k_prob_wg_size;
    if (lsize == 0) lsize = 1;
    size_t num_groups = (reg->dim + lsize - 1) / lsize;
    if (num_groups == 0) num_groups = 1;
    if (num_groups > 256) num_groups = 256;
    size_t global_size = num_groups * lsize;

    cl_int err = CL_SUCCESS;
    cl_mem partial_buf = clCreateBuffer(cl_ctx, CL_MEM_WRITE_ONLY, num_groups * sizeof(qc2_float), NULL, &err);
    if (err != CL_SUCCESS || !partial_buf) return 0;

    cl_ulong dim_arg = (cl_ulong)reg->dim;
    cl_uint q_arg = (cl_uint)target_qubit;
    cl_uint b_arg = (cl_uint)(bit_val ? 1 : 0);

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_reduce_prob_bit, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_reduce_prob_bit, arg_idx++, sizeof(cl_ulong), &dim_arg);
    err |= clSetKernelArg(k_reduce_prob_bit, arg_idx++, sizeof(cl_uint), &q_arg);
    err |= clSetKernelArg(k_reduce_prob_bit, arg_idx++, sizeof(cl_uint), &b_arg);
    err |= clSetKernelArg(k_reduce_prob_bit, arg_idx++, sizeof(cl_mem), &partial_buf);
    err |= clSetKernelArg(k_reduce_prob_bit, arg_idx++, lsize * sizeof(qc2_float), NULL);
    if (err == CL_SUCCESS) {
        err = clEnqueueNDRangeKernel(cl_queue, k_reduce_prob_bit, 1, NULL, &global_size, &lsize, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) {
        clReleaseMemObject(partial_buf);
        return 0;
    }

    qc2_float partials[256];
    err = clEnqueueReadBuffer(cl_queue, partial_buf, CL_TRUE, 0, num_groups * sizeof(qc2_float), partials, 0, NULL, NULL);
    clReleaseMemObject(partial_buf);
    if (err != CL_SUCCESS) return 0;

    qc2_float total = QC2_0_0;
    for (size_t i = 0; i < num_groups; i++) {
        total += partials[i];
    }
    *out_prob = total;
    return 1;
}

/**
 * @brief Computes pure-state fidelity |<reg1|reg2>|^2 on the OpenCL device using work-group reduction.
 *
 * Only transfers up to 256 partial complex sums back to the host instead of full state vectors.
 *
 * @param reg1 First Qc2Register
 * @param reg2 Second Qc2Register
 * @param out_fid Output pointer for the computed fidelity
 * @return 1 on success, 0 on failure.
 */
int qc2_internal_fidelity_opencl(const Qc2Register *reg1, const Qc2Register *reg2, qc2_float *out_fid) {
    if (!reg1 || !reg2 || !reg1->device_amplitudes || !reg2->device_amplitudes ||
        !cl_ctx || !cl_queue || !cl_device || !k_reduce_fidelity_dot || !out_fid) {
        return 0;
    }

    size_t lsize = k_fid_wg_size;
    if (lsize == 0) lsize = 1;
    size_t num_groups = (reg1->dim + lsize - 1) / lsize;
    if (num_groups == 0) num_groups = 1;
    if (num_groups > 256) num_groups = 256;
    size_t global_size = num_groups * lsize;

    cl_int err = CL_SUCCESS;
    cl_mem partial_buf = clCreateBuffer(cl_ctx, CL_MEM_WRITE_ONLY, num_groups * sizeof(qc2_cl_complex), NULL, &err);
    if (err != CL_SUCCESS || !partial_buf) return 0;

    cl_ulong dim_arg = (cl_ulong)reg1->dim;

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_reduce_fidelity_dot, arg_idx++, sizeof(cl_mem), &reg1->device_amplitudes);
    err |= clSetKernelArg(k_reduce_fidelity_dot, arg_idx++, sizeof(cl_mem), &reg2->device_amplitudes);
    err |= clSetKernelArg(k_reduce_fidelity_dot, arg_idx++, sizeof(cl_ulong), &dim_arg);
    err |= clSetKernelArg(k_reduce_fidelity_dot, arg_idx++, sizeof(cl_mem), &partial_buf);
    err |= clSetKernelArg(k_reduce_fidelity_dot, arg_idx++, lsize * sizeof(qc2_cl_complex), NULL);
    if (err == CL_SUCCESS) {
        err = clEnqueueNDRangeKernel(cl_queue, k_reduce_fidelity_dot, 1, NULL, &global_size, &lsize, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) {
        clReleaseMemObject(partial_buf);
        return 0;
    }

    qc2_cl_complex partials[256];
    err = clEnqueueReadBuffer(cl_queue, partial_buf, CL_TRUE, 0, num_groups * sizeof(qc2_cl_complex), partials, 0, NULL, NULL);
    clReleaseMemObject(partial_buf);
    if (err != CL_SUCCESS) return 0;

    qc2_float dot_re = QC2_0_0;
    qc2_float dot_im = QC2_0_0;
    for (size_t i = 0; i < num_groups; i++) {
        dot_re += (qc2_float)partials[i].s[0];
        dot_im += (qc2_float)partials[i].s[1];
    }
    *out_fid = dot_re * dot_re + dot_im * dot_im;
    return 1;
}

int qc2_internal_apply_swap_gate_opencl(Qc2Register *reg, int qubit1, int qubit2) {
    if (!reg || !reg->device_amplitudes || !cl_queue || !k_apply_swap_gate) return 0;
    if (reg->n_qubits < 2 || reg->dim < 4 || qubit1 == qubit2) return 0;

    cl_int err = CL_SUCCESS;
    unsigned int q1_arg = (unsigned int)qubit1;
    unsigned int q2_arg = (unsigned int)qubit2;

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_apply_swap_gate, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_apply_swap_gate, arg_idx++, sizeof(unsigned int), &q1_arg);
    err |= clSetKernelArg(k_apply_swap_gate, arg_idx++, sizeof(unsigned int), &q2_arg);
    if (err == CL_SUCCESS) {
        size_t global_work_size = reg->dim >> 2;
        err = clEnqueueNDRangeKernel(cl_queue, k_apply_swap_gate, 1, NULL, &global_work_size, NULL, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) return 0;
    reg->device_dirty = 1;
    return 1;
}

int qc2_internal_apply_iswap_gate_opencl(Qc2Register *reg, int qubit1, int qubit2) {
    if (!reg || !reg->device_amplitudes || !cl_queue || !k_apply_iswap_gate) return 0;
    if (reg->n_qubits < 2 || reg->dim < 4 || qubit1 == qubit2) return 0;

    cl_int err = CL_SUCCESS;
    unsigned int q1_arg = (unsigned int)qubit1;
    unsigned int q2_arg = (unsigned int)qubit2;

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_apply_iswap_gate, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_apply_iswap_gate, arg_idx++, sizeof(unsigned int), &q1_arg);
    err |= clSetKernelArg(k_apply_iswap_gate, arg_idx++, sizeof(unsigned int), &q2_arg);
    if (err == CL_SUCCESS) {
        size_t global_work_size = reg->dim >> 2;
        err = clEnqueueNDRangeKernel(cl_queue, k_apply_iswap_gate, 1, NULL, &global_work_size, NULL, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) return 0;
    reg->device_dirty = 1;
    return 1;
}

int qc2_internal_collapse_measure_opencl(Qc2Register *reg, int target_qubit, int outcome, qc2_float norm_factor) {
    if (!reg || !reg->device_amplitudes || !cl_queue || !k_collapse_measure_bit) return 0;

    cl_int err = CL_SUCCESS;
    cl_ulong dim_arg = (cl_ulong)reg->dim;
    cl_uint q_arg = (cl_uint)target_qubit;
    cl_uint out_arg = (cl_uint)(outcome ? 1 : 0);

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_collapse_measure_bit, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_collapse_measure_bit, arg_idx++, sizeof(cl_ulong), &dim_arg);
    err |= clSetKernelArg(k_collapse_measure_bit, arg_idx++, sizeof(cl_uint), &q_arg);
    err |= clSetKernelArg(k_collapse_measure_bit, arg_idx++, sizeof(cl_uint), &out_arg);
    err |= clSetKernelArg(k_collapse_measure_bit, arg_idx++, sizeof(qc2_float), &norm_factor);
    if (err == CL_SUCCESS) {
        size_t global_work_size = reg->dim;
        err = clEnqueueNDRangeKernel(cl_queue, k_collapse_measure_bit, 1, NULL, &global_work_size, NULL, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) return 0;
    reg->device_dirty = 1;
    return 1;
}

int qc2_internal_scale_state_opencl(Qc2Register *reg, qc2_float factor) {
    if (!reg || !reg->device_amplitudes || !cl_queue || !k_scale_state) return 0;

    cl_int err = CL_SUCCESS;
    cl_ulong dim_arg = (cl_ulong)reg->dim;

    qc2_cl_lock();
    cl_uint arg_idx = 0;
    err |= clSetKernelArg(k_scale_state, arg_idx++, sizeof(cl_mem), &reg->device_amplitudes);
    err |= clSetKernelArg(k_scale_state, arg_idx++, sizeof(cl_ulong), &dim_arg);
    err |= clSetKernelArg(k_scale_state, arg_idx++, sizeof(qc2_float), &factor);
    if (err == CL_SUCCESS) {
        size_t global_work_size = reg->dim;
        err = clEnqueueNDRangeKernel(cl_queue, k_scale_state, 1, NULL, &global_work_size, NULL, 0, NULL, NULL);
    }
    qc2_cl_unlock();

    if (err != CL_SUCCESS) return 0;
    reg->device_dirty = 1;
    return 1;
}
#endif
