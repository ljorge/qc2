#include "qc2.h"
#include <stdio.h>
#include <stdlib.h>

#define COUNT_QUBITS 4
#define TARGET_QUBIT 4

static int apply_inverse_qft(Qc2Register *reg, int n) {
    for (int i = 0; i < n / 2; i++) {
        if (!qc2_swap(reg, i, n - 1 - i)) return 0;
    }
    for (int i = n - 1; i >= 0; i--) {
        for (int j = n - 1; j > i; j--) {
            int k = j - i + 1;
            qc2_float angle = -QC2_PI / (qc2_float)(1 << (k - 1));
            if (!qc2_cp(reg, j, i, angle)) return 0;
        }
        if (!qc2_hadamard(reg, i)) return 0;
    }
    return 1;
}

static int run_qpe_case(int m, int mode, const char *label) {
    Qc2Register *reg = qc2_create_register(COUNT_QUBITS + 1);
    if (!reg) return 0;

    int ok = 1;
    // Mode 0: eigenstate |1>, controlled-phase via qc2_cp
    // Mode 1: eigenstate |1>, controlled-U via qc2_cu lambda parameter
    // Mode 2: eigenstate |0>, controlled-U via qc2_cu gamma parameter
    if (mode != 2) {
        ok = ok && qc2_pauli_x(reg, TARGET_QUBIT);
    }

    ok = ok && qc2_hadamard_row(reg, 0, COUNT_QUBITS);

    qc2_float denom = (qc2_float)(1 << COUNT_QUBITS);
    qc2_float phi = (qc2_float)m / denom;

    for (int j = 0; ok && j < COUNT_QUBITS; j++) {
        qc2_float power = (qc2_float)(1 << (COUNT_QUBITS - 1 - j));
        qc2_float angle = QC2_PI_DOUBLE * phi * power;
        if (mode == 0) {
            ok = qc2_cp(reg, j, TARGET_QUBIT, angle);
        } else if (mode == 1) {
            ok = qc2_cu(reg, j, TARGET_QUBIT, QC2_0_0, QC2_0_0, angle, QC2_0_0);
        } else {
            ok = qc2_cu(reg, j, TARGET_QUBIT, QC2_0_0, QC2_0_0, QC2_0_0, angle);
        }
    }

    ok = ok && apply_inverse_qft(reg, COUNT_QUBITS);

    if (ok) {
        for (int j = 0; j < COUNT_QUBITS; j++) {
            int expected_bit = (m >> (COUNT_QUBITS - 1 - j)) & 1;
            qc2_float p = (expected_bit == 1) ? qc2_get_prob_one(reg, j) : qc2_get_prob_zero(reg, j);
            if (QC2_ABS(p - QC2_1_0) > QC2_TEST_TOLERANCE) {
                ok = 0;
                break;
            }
        }
    }

    int measured = 0;
    for (int j = 0; j < COUNT_QUBITS; j++) {
        int bit = qc2_measure(reg, j);
        if (bit < 0) {
            ok = 0;
            break;
        }
        measured = (measured << 1) | bit;
    }
    if (measured != m) {
        ok = 0;
    }

    printf("[%s] expected=%d/16 measured=%d/16 -> %s\n",
           label, m, measured, ok ? "PASS" : "FAIL");
    qc2_destroy_register(reg);
    return ok;
}

int main(void) {
    if (!qc2_init()) {
        fprintf(stderr, "Failed to initialize QC library.\n");
        return 1;
    }

    printf("Quantum Phase Estimation (QPE) Verification Test (%d counting qubits)\n", COUNT_QUBITS);

    int all_ok = 1;
    if (!run_qpe_case(2, 0, "cp  T-gate phi=1/8  ")) all_ok = 0;
    if (!run_qpe_case(11, 1, "cu  lambda phi=11/16")) all_ok = 0;
    if (!run_qpe_case(5, 2, "cu  gamma  phi=5/16 ")) all_ok = 0;

    if (all_ok) {
        printf("\nSUCCESS: QPE recovered all dyadic phases exactly.\n");
    } else {
        printf("\nFAILURE: QPE verification failed.\n");
    }

    qc2_destroy();
    return all_ok ? 0 : 1;
}
