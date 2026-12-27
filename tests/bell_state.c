#include "qc2.h"
#include <stdio.h>

#define NUM_SHOTS 10

int main(void) {
    if (!qc2_init()) {
        fprintf(stderr, "Failed to initialize QC library.\n");
        return 1;
    }
    printf("Bell State Simulation (Correlated Qubits)\n");

    Qc2Register *reg = qc2_create_register(2);
    if (!reg) {
        fprintf(stderr, "Failed to allocate register.\n");
        qc2_destroy();
        return 1;
    }

    const qc2_float inv_s2 = QC2_1_0 / QC2_SQRT(QC2_2_0);
    int success = 1;

    for (int shot = 0; shot < NUM_SHOTS; shot++) {
        qc2_reset(reg);
        qc2_hadamard(reg, 0);
        qc2_cnot(reg, 0, 1);

        qc2_float p0 = qc2_get_prob_one(reg, 0);
        qc2_float p1 = qc2_get_prob_one(reg, 1);

        if (QC2_ABS(p0 - QC2_0_5) > QC2_TEST_TOLERANCE || QC2_ABS(p1 - QC2_0_5) > QC2_TEST_TOLERANCE) {
            printf("FAILURE (shot %d): Unexpected probabilities P(Q0=1)=%.3" QC2_FMT ", P(Q1=1)=%.3" QC2_FMT "\n",
                   shot, p0, p1);
            success = 0;
            break;
        }

        qc2_sync_host(reg);
        if (QC2_ABS(QC2_CREAL(reg->amplitudes[0]) - inv_s2) > QC2_TEST_TOLERANCE ||
            QC2_ABS(QC2_CREAL(reg->amplitudes[3]) - inv_s2) > QC2_TEST_TOLERANCE ||
            QC2_CABS(reg->amplitudes[1]) > QC2_TEST_TOLERANCE ||
            QC2_CABS(reg->amplitudes[2]) > QC2_TEST_TOLERANCE) {
            printf("FAILURE (shot %d): Unexpected Bell state amplitudes.\n", shot);
            success = 0;
            break;
        }

        if (shot == 0) {
            qc2_print_state(reg);
            printf("\nProbabilities before measurement:\n");
            printf("P(Q0=1): %.2" QC2_FMT "\n", p0);
            printf("P(Q1=1): %.2" QC2_FMT "\n", p1);
        }

        int m0 = qc2_measure(reg, 0);
        size_t expected_idx = (m0 == 1) ? 3 : 0;
        if (QC2_ABS(QC2_CREAL(reg->amplitudes[expected_idx]) - QC2_1_0) > QC2_TEST_TOLERANCE ||
            QC2_ABS(QC2_CIMAG(reg->amplitudes[expected_idx])) > QC2_TEST_TOLERANCE) {
            printf("FAILURE (shot %d): Collapsed amplitude mismatch after measuring Q0=%d.\n", shot, m0);
            success = 0;
            break;
        }

        int m1 = qc2_measure(reg, 1);
        if (shot == 0) {
            printf("\nMeasured Q0=%d, Q1=%d\n", m0, m1);
        }
        if (m0 != m1) {
            printf("FAILURE (shot %d): Measurements are NOT correlated (%d vs %d)!\n", shot, m0, m1);
            success = 0;
            break;
        }
    }

    if (success) {
        printf("\nSUCCESS: Measurements are correlated!\n");
    } else {
        printf("\nFAILURE: Bell state verification failed!\n");
    }

    qc2_destroy_register(reg);
    qc2_destroy();
    return success ? 0 : 1;
}
