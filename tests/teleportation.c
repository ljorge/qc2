#include "qc2.h"
#include <stdio.h>
#include <stdlib.h>

static int complex_close(qc2_complex a, qc2_complex b) {
    return QC2_ABS(QC2_CREAL(a) - QC2_CREAL(b)) < QC2_TEST_TOLERANCE &&
           QC2_ABS(QC2_CIMAG(a) - QC2_CIMAG(b)) < QC2_TEST_TOLERANCE;
}

static int run_teleport_case(qc2_float theta, qc2_float phi, qc2_float lambda,
                             int trials, const char *label) {
    Qc2Register *ref = qc2_create_register(1);
    Qc2Register *reg = qc2_create_register(3);
    if (!ref || !reg) {
        qc2_destroy_register(ref);
        qc2_destroy_register(reg);
        return 0;
    }

    int ok = qc2_u3(ref, 0, theta, phi, lambda);
    qc2_sync_host(ref);
    qc2_float ref_p0 = qc2_get_prob_zero(ref, 0);
    qc2_float ref_p1 = qc2_get_prob_one(ref, 0);

    const int trace_q[2] = {0, 1};
    const int rem_q[1] = {2};
    int seen_branches[4] = {0, 0, 0, 0};

    for (int t = 0; ok && t < trials; t++) {
        qc2_reset(reg);

        // Prepare payload |psi> on qubit 0
        ok = qc2_u3(reg, 0, theta, phi, lambda);
        // Share Bell pair between qubit 1 (Alice) and qubit 2 (Bob)
        ok = ok && qc2_hadamard(reg, 1) && qc2_cnot(reg, 1, 2);
        // Alice measures (q0, q1) in the Bell basis
        ok = ok && qc2_cnot(reg, 0, 1) && qc2_hadamard(reg, 0);

        int m0 = qc2_measure(reg, 0);
        int m1 = qc2_measure(reg, 1);
        if (m0 < 0 || m0 > 1 || m1 < 0 || m1 > 1) {
            ok = 0;
            break;
        }
        seen_branches[(m1 << 1) | m0]++;

        // Classical conditional Pauli corrections on Bob's qubit 2
        if (m1 == 1) ok = ok && qc2_pauli_x(reg, 2);
        if (m0 == 1) ok = ok && qc2_pauli_z(reg, 2);
        if (!ok) break;

        qc2_sync_host(reg);
        size_t idx0 = (size_t)m0 | ((size_t)m1 << 1);
        size_t idx1 = idx0 | ((size_t)1 << 2);

        for (size_t i = 0; i < reg->dim; i++) {
            qc2_complex expected = qc2_cfrom_real(QC2_0_0);
            if (i == idx0) expected = ref->amplitudes[0];
            if (i == idx1) expected = ref->amplitudes[1];
            if (!complex_close(reg->amplitudes[i], expected)) {
                ok = 0;
                break;
            }
        }
        if (!ok) break;

        qc2_float *probs = qc2_partial_trace(reg, trace_q, 2, rem_q, 1);
        if (!probs) {
            ok = 0;
            break;
        }
        if (QC2_ABS(probs[0] - ref_p0) > QC2_TEST_TOLERANCE ||
            QC2_ABS(probs[1] - ref_p1) > QC2_TEST_TOLERANCE) {
            ok = 0;
        }
        free(probs);
    }

    printf("[%s] trials=%d branches=[%d,%d,%d,%d] -> %s\n",
           label, trials,
           seen_branches[0], seen_branches[1], seen_branches[2], seen_branches[3],
           ok ? "PASS" : "FAIL");

    qc2_destroy_register(reg);
    qc2_destroy_register(ref);
    return ok;
}

int main(void) {
    if (!qc2_init()) {
        fprintf(stderr, "Failed to initialize QC library.\n");
        return 1;
    }

    qc2_seed(42U);
    printf("Quantum Teleportation Verification Test\n");

    int all_ok = 1;
    if (!run_teleport_case(QC2_0_0, QC2_0_0, QC2_0_0, 8, "|0>                ")) all_ok = 0;
    if (!run_teleport_case(QC2_PI, QC2_0_0, QC2_PI, 8, "|1>                ")) all_ok = 0;
    if (!run_teleport_case(QC2_PI_HALF, QC2_0_0, QC2_PI, 8, "|+>                ")) all_ok = 0;
    if (!run_teleport_case(QC2_PI_HALF, QC2_PI_HALF, QC2_PI, 8, "|+i>               ")) all_ok = 0;
    if (!run_teleport_case((qc2_float)1.23, (qc2_float)0.77, (qc2_float)2.15, 16, "U3(1.23,0.77,2.15) ")) all_ok = 0;
    if (!run_teleport_case((qc2_float)2.41, (qc2_float)-1.15, (qc2_float)0.42, 16, "U3(2.41,-1.15,0.42)")) all_ok = 0;

    if (all_ok) {
        printf("\nSUCCESS: Teleportation reconstructed every target state exactly.\n");
    } else {
        printf("\nFAILURE: Teleportation verification failed.\n");
    }

    qc2_destroy();
    return all_ok ? 0 : 1;
}
