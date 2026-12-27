#include "../qc2.h"

#define NUM_SHOTS 10

int main(void) {
    if (!qc2_init()) {
        fprintf(stderr, "Failed to initialize QC library.\n");
        return 1;
    }
    printf("Bell State Simulation (Correlated Qubits)\n");

    QuantumRegister *reg = create_register(2);
    if (!reg) {
        fprintf(stderr, "Failed to allocate register.\n");
        qc2_destroy();
        return 1;
    }

    const qfloat inv_s2 = Q_1_0 / Q_SQRT(Q_2_0);
    int success = 1;

    for (int shot = 0; shot < NUM_SHOTS; shot++) {
        qc2_reset(reg);
        q_hadamard(reg, 0);
        q_cnot(reg, 0, 1);

        qfloat p0 = get_prob_one(reg, 0);
        qfloat p1 = get_prob_one(reg, 1);

        if (Q_ABS(p0 - Q_0_5) > Q_TEST_TOLERANCE || Q_ABS(p1 - Q_0_5) > Q_TEST_TOLERANCE) {
            printf("FAILURE (shot %d): Unexpected probabilities P(Q0=1)=%.3" Q_FMT ", P(Q1=1)=%.3" Q_FMT "\n",
                   shot, p0, p1);
            success = 0;
            break;
        }

        if (Q_ABS(Q_CREAL(reg->amplitudes[0]) - inv_s2) > Q_TEST_TOLERANCE ||
            Q_ABS(Q_CREAL(reg->amplitudes[3]) - inv_s2) > Q_TEST_TOLERANCE ||
            Q_CABS(reg->amplitudes[1]) > Q_TEST_TOLERANCE ||
            Q_CABS(reg->amplitudes[2]) > Q_TEST_TOLERANCE) {
            printf("FAILURE (shot %d): Unexpected Bell state amplitudes.\n", shot);
            success = 0;
            break;
        }

        if (shot == 0) {
            print_state(reg);
            printf("\nProbabilities before measurement:\n");
            printf("P(Q0=1): %.2" Q_FMT "\n", p0);
            printf("P(Q1=1): %.2" Q_FMT "\n", p1);
        }

        int m0 = measure(reg, 0);
        size_t expected_idx = (m0 == 1) ? 3 : 0;
        if (Q_ABS(Q_CREAL(reg->amplitudes[expected_idx]) - Q_1_0) > Q_TEST_TOLERANCE ||
            Q_ABS(Q_CIMAG(reg->amplitudes[expected_idx])) > Q_TEST_TOLERANCE) {
            printf("FAILURE (shot %d): Collapsed amplitude mismatch after measuring Q0=%d.\n", shot, m0);
            success = 0;
            break;
        }

        int m1 = measure(reg, 1);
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

    destroy_register(reg);
    qc2_destroy();
    return success ? 0 : 1;
}
