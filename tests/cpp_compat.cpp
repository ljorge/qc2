#include "qc2.h"
#include <cstdio>

int main() {
    if (!qc2_init()) {
        std::fprintf(stderr, "[FAIL] qc2_init() failed in C++.\n");
        return 1;
    }

    Qc2Register *reg = qc2_create_register(2);
    if (!reg) {
        std::fprintf(stderr, "[FAIL] qc2_create_register() failed in C++.\n");
        qc2_destroy();
        return 1;
    }

    int ok = 1;
    const qc2_float inv_sqrt2 = QC2_1_0 / QC2_SQRT(QC2_2_0);

    if (!qc2_hadamard(reg, 0) || !qc2_cnot(reg, 0, 1)) {
        std::fprintf(stderr, "[FAIL] Bell gate sequence failed in C++.\n");
        ok = 0;
    }

    qc2_float p1 = qc2_get_prob_one(reg, 1);
    if (QC2_ABS(p1 - QC2_0_5) > QC2_TEST_TOLERANCE) {
        std::fprintf(stderr, "[FAIL] Bell prob(Q1=1) mismatch in C++.\n");
        ok = 0;
    }

    qc2_sync_host(reg);
    qc2_complex a0 = reg->amplitudes[0];
    qc2_complex a3 = reg->amplitudes[3];
    if (QC2_ABS(QC2_CREAL(a0) - inv_sqrt2) > QC2_TEST_TOLERANCE ||
        QC2_ABS(QC2_CIMAG(a0)) > QC2_TEST_TOLERANCE ||
        QC2_ABS(QC2_CREAL(a3) - inv_sqrt2) > QC2_TEST_TOLERANCE ||
        QC2_ABS(QC2_CIMAG(a3)) > QC2_TEST_TOLERANCE) {
        std::fprintf(stderr, "[FAIL] Bell amplitudes mismatch in C++.\n");
        ok = 0;
    }

    // Exercise rotation gates and fidelity
    Qc2Register *copy = qc2_copy(reg);
    if (!copy || !qc2_ryy(reg, 0, 1, QC2_PI_HALF) || !qc2_rx(reg, 0, QC2_PI_QUARTER)) {
        std::fprintf(stderr, "[FAIL] Rotation gates failed in C++.\n");
        ok = 0;
    } else {
        qc2_float self_fid = qc2_fidelity(copy, copy);
        if (QC2_ABS(self_fid - QC2_1_0) > QC2_TEST_TOLERANCE) {
            std::fprintf(stderr, "[FAIL] Fidelity mismatch in C++.\n");
            ok = 0;
        }
    }

    // Verify complex arithmetic macros and portable helpers work with std::complex
    qc2_complex phase = QC2_CEXP(qc2_cscale(QC2_I, QC2_PI_HALF));
    qc2_complex sum = qc2_cadd(phase, qc2_cconj(phase));
    if (QC2_ABS(QC2_CABS(phase) - QC2_1_0) > QC2_TEST_TOLERANCE ||
        QC2_ABS(QC2_CABS(sum)) > QC2_TEST_TOLERANCE) {
        std::fprintf(stderr, "[FAIL] QC2_CEXP / QC2_CABS / qc2_cconj mismatch in C++.\n");
        ok = 0;
    }

    // Exercise 1q gate fusion API in C++
    Qc2Gate1Q gx = qc2_gate1q(
        qc2_cfrom_real(QC2_0_0), qc2_cfrom_real(QC2_1_0),
        qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0)
    );
    Qc2Gate1Q gx2 = qc2_fuse_1q(gx, gx);
    if (!qc2_apply_1q_matrix(copy, 0, gx2)) {
        std::fprintf(stderr, "[FAIL] qc2_apply_1q_matrix() failed in C++.\n");
        ok = 0;
    }

    int m = qc2_measure(reg, 0);
    if (m != 0 && m != 1) {
        std::fprintf(stderr, "[FAIL] qc2_measure() returned invalid result in C++.\n");
        ok = 0;
    }

    if (copy) qc2_destroy_register(copy);
    qc2_destroy_register(reg);
    qc2_destroy();

    if (!ok) return 1;
    std::printf("SUCCESS: C++17 compatibility verified (sizeof(qc2_float)=%zu).\n", sizeof(qc2_float));
    return 0;
}
