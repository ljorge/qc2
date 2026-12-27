#include "qc2.h"
#include <stdio.h>
#include <stdlib.h>

static qc2_float amp_prob(qc2_complex a) {
    qc2_float re = QC2_CREAL(a);
    qc2_float im = QC2_CIMAG(a);
    return re * re + im * im;
}

static int apply_multi_cz(Qc2Register *reg) {
    if (reg->n_qubits == 2) {
        return qc2_cz(reg, 0, 1);
    }
    return qc2_ccz(reg, 0, 1, 2);
}

static int apply_oracle(Qc2Register *reg, size_t target) {
    for (int q = 0; q < reg->n_qubits; q++) {
        if (((target >> q) & (size_t)1) == 0) {
            if (!qc2_pauli_x(reg, q)) return 0;
        }
    }
    if (!apply_multi_cz(reg)) return 0;
    for (int q = 0; q < reg->n_qubits; q++) {
        if (((target >> q) & (size_t)1) == 0) {
            if (!qc2_pauli_x(reg, q)) return 0;
        }
    }
    return 1;
}

static int apply_diffuser(Qc2Register *reg) {
    if (!qc2_walsh(reg)) return 0;
    for (int q = 0; q < reg->n_qubits; q++) {
        if (!qc2_pauli_x(reg, q)) return 0;
    }
    if (!apply_multi_cz(reg)) return 0;
    for (int q = 0; q < reg->n_qubits; q++) {
        if (!qc2_pauli_x(reg, q)) return 0;
    }
    return qc2_walsh(reg);
}

static int run_grover_2q(size_t target) {
    Qc2Register *reg = qc2_create_register(2);
    if (!reg) return 0;

    int ok = qc2_walsh(reg) && apply_oracle(reg, target) && apply_diffuser(reg);
    qc2_sync_host(reg);

    if (ok) {
        for (size_t i = 0; i < reg->dim; i++) {
            qc2_float expected = (i == target) ? QC2_1_0 : QC2_0_0;
            qc2_float p = amp_prob(reg->amplitudes[i]);
            if (QC2_ABS(p - expected) > QC2_TEST_TOLERANCE) {
                ok = 0;
                break;
            }
        }
    }

    int m0 = qc2_measure(reg, 0);
    int m1 = qc2_measure(reg, 1);
    size_t measured = (size_t)m0 | ((size_t)m1 << 1);
    if (m0 < 0 || m1 < 0 || measured != target) {
        ok = 0;
    }

    printf("[2q target=%zu] measured=%zu -> %s\n", target, measured, ok ? "PASS" : "FAIL");
    qc2_destroy_register(reg);
    return ok;
}

static int run_grover_3q(size_t target) {
    Qc2Register *reg = qc2_create_register(3);
    if (!reg) return 0;

    int ok = qc2_walsh(reg);
    for (int iter = 0; ok && iter < 2; iter++) {
        ok = apply_oracle(reg, target) && apply_diffuser(reg);
    }
    qc2_sync_host(reg);

    const qc2_float p_target_expected = (qc2_float)121.0 / (qc2_float)128.0;
    const qc2_float p_other_expected = (qc2_float)1.0 / (qc2_float)128.0;
    qc2_float p_target = QC2_0_0;

    if (ok) {
        for (size_t i = 0; i < reg->dim; i++) {
            qc2_float p = amp_prob(reg->amplitudes[i]);
            qc2_float expected = (i == target) ? p_target_expected : p_other_expected;
            if (i == target) p_target = p;
            if (QC2_ABS(p - expected) > QC2_TEST_TOLERANCE) {
                ok = 0;
                break;
            }
        }
    }

    printf("[3q target=%zu] P(target)=%.7" QC2_FMT " (expected %.7" QC2_FMT ") -> %s\n",
           target, p_target, p_target_expected, ok ? "PASS" : "FAIL");
    qc2_destroy_register(reg);
    return ok;
}

int main(void) {
    if (!qc2_init()) {
        fprintf(stderr, "Failed to initialize QC library.\n");
        return 1;
    }

    printf("Grover's Search Verification Test\n");

    const size_t targets_2q[3] = {0, 2, 3};
    const size_t targets_3q[3] = {0, 5, 7};
    int all_ok = 1;

    for (size_t i = 0; i < 3; i++) {
        if (!run_grover_2q(targets_2q[i])) all_ok = 0;
    }
    for (size_t i = 0; i < 3; i++) {
        if (!run_grover_3q(targets_3q[i])) all_ok = 0;
    }

    if (all_ok) {
        printf("\nSUCCESS: Grover amplitude amplification matches exact theory.\n");
    } else {
        printf("\nFAILURE: Grover verification failed.\n");
    }

    qc2_destroy();
    return all_ok ? 0 : 1;
}
