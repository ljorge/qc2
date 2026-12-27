#include "qc2.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#if defined(QC2_USE_OPENMP)
#include <omp.h>
#endif

#define DEFAULT_QUBITS 4

static double get_time_sec(void) {
#if defined(QC2_USE_OPENMP)
    return omp_get_wtime();
#elif defined(TIME_UTC)
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#else
    return (double)clock() / CLOCKS_PER_SEC;
#endif
}

int main(int argc, const char *argv[]) {
    if (!qc2_init()) {
        fprintf(stderr, "Failed to initialize QC library.\n");
        return 1;
    }

    int n_qubits = DEFAULT_QUBITS;
    if (argc > 1) {
        n_qubits = atoi(argv[1]);
        if (n_qubits < 2) n_qubits = 2;
        if (n_qubits > 30) {
            printf("Warning: %d qubits requested. This requires significant RAM.\n", n_qubits);
        }
    }

    printf("GHZ State Simulation for %d qubits\n", n_qubits);
    printf("Expected Entanglement: |00...0> + |11...1>\n");

    double start_time = get_time_sec();
    Qc2Register *reg = qc2_create_register(n_qubits);
    if (!reg) {
        fprintf(stderr, "Failed to allocate register for %d qubits.\n", n_qubits);
        qc2_destroy();
        return 1;
    }

    printf("1. Applying Hadamard to Q0...\n");
    qc2_hadamard(reg, 0);

    printf("2. Entangling chain (CNOTs 0->1, 1->2...)\n");
    for (int i = 0; i < n_qubits - 1; i++) {
        qc2_cnot(reg, i, i + 1);
    }

    double end_comp = get_time_sec();
    printf("State preparation took: %.4f seconds\n", end_comp - start_time);

    // Pre-measurement verification of GHZ amplitudes and probability
    const qc2_float inv_s2 = QC2_1_0 / QC2_SQRT(QC2_2_0);
    qc2_float p0 = qc2_get_prob_one(reg, 0);
    qc2_sync_host(reg); // Sync OpenCL host memory before reading amplitudes directly
    int state_ok = (QC2_ABS(p0 - QC2_0_5) < QC2_TEST_TOLERANCE) &&
                   (QC2_ABS(QC2_CREAL(reg->amplitudes[0]) - inv_s2) < QC2_TEST_TOLERANCE) &&
                   (QC2_ABS(QC2_CREAL(reg->amplitudes[reg->dim - 1]) - inv_s2) < QC2_TEST_TOLERANCE);

    if (!state_ok) {
        printf("\nFAILURE: Pre-measurement GHZ state verification failed!\n");
    }

    printf("3. Measuring all qubits...\n");
    int first_measure = qc2_measure(reg, 0);
    int correlated = 1;

    char *result_str = malloc((size_t)n_qubits + 1);
    if (result_str) {
        result_str[0] = (char)('0' + first_measure);
        for (int i = 1; i < n_qubits; i++) {
            int m = qc2_measure(reg, i);
            result_str[i] = (char)('0' + m);
            if (m != first_measure) correlated = 0;
        }
        result_str[n_qubits] = '\0';

        if (n_qubits <= 64) {
            printf("Measurement Result: |%s>\n", result_str);
        } else {
            printf("Measurement Result: (Too long to print)\n");
        }
        free(result_str);
    } else {
        for (int i = 1; i < n_qubits; i++) {
            int m = qc2_measure(reg, i);
            if (m != first_measure) correlated = 0;
        }
    }

    if (state_ok && correlated) {
        printf("\nSUCCESS: All qubits collapsed to %d (Perfect Correlation).\n", first_measure);
    } else {
        printf("\nFAILURE: Qubits are NOT correlated or state was invalid!\n");
    }

    qc2_destroy_register(reg);
    qc2_destroy();
    return (state_ok && correlated) ? 0 : 1;
}
