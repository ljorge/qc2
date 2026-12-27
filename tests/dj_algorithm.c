#include "../qc2.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#if defined(QC2_USE_OPENMP)
#include <omp.h>
#endif

#define DEFAULT_QUBITS 10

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

typedef enum {
    ORACLE_CONSTANT_ZERO = 0,
    ORACLE_CONSTANT_ONE = 1,
    ORACLE_BALANCED = 2
} OracleType;

static int run_dj_case(Qc2Register *reg, int n_data, OracleType type) {
    const char *label = (type == ORACLE_CONSTANT_ZERO) ? "CONSTANT_ZERO"
                      : (type == ORACLE_CONSTANT_ONE)  ? "CONSTANT_ONE "
                                                       : "BALANCED     ";
    qc2_reset(reg);

    // 1. Initialization
    qc2_pauli_x(reg, n_data);
    qc2_hadamard(reg, n_data);
    for (int i = 0; i < n_data; i++) {
        qc2_hadamard(reg, i);
    }

    // 2. Oracle
    if (type == ORACLE_CONSTANT_ONE) {
        qc2_pauli_x(reg, n_data);
    } else if (type == ORACLE_BALANCED) {
        qc2_cnot(reg, 0, n_data);
    }

    // 3. Final H on data qubits
    for (int i = 0; i < n_data; i++) {
        qc2_hadamard(reg, i);
    }

    // 4. Measure data qubits
    int all_zeros = 1;
    int first_bit = 0;
    printf("[%s] Measured: ", label);
    for (int i = 0; i < n_data; i++) {
        int m = qc2_measure(reg, i);
        if (i == 0) first_bit = m;
        printf("%d", m);
        if (m != 0) all_zeros = 0;
    }

    int ok = 0;
    if (type == ORACLE_BALANCED) {
        ok = (!all_zeros && first_bit == 1);
    } else {
        ok = all_zeros;
    }

    printf(" | Prediction: %s -> %s\n", all_zeros ? "CONSTANT" : "BALANCED", ok ? "PASS" : "FAIL");
    return ok;
}

int main(int argc, const char *argv[]) {
    if (!qc2_init()) {
        fprintf(stderr, "Failed to initialize QC library.\n");
        return 1;
    }

    int n_total = DEFAULT_QUBITS;
    if (argc > 1) {
        n_total = atoi(argv[1]);
        if (n_total < 2) n_total = 2;
    }

    int n_data = n_total - 1;
    printf("Deutsch-Jozsa Algorithm for %d qubits (%d data + 1 ancilla)\n", n_total, n_data);

    double start_time = get_time_sec();
    Qc2Register *reg = qc2_create_register(n_total);
    if (!reg) {
        fprintf(stderr, "Failed to allocate register.\n");
        qc2_destroy();
        return 1;
    }

    int all_ok = 1;
    if (!run_dj_case(reg, n_data, ORACLE_CONSTANT_ZERO)) all_ok = 0;
    if (!run_dj_case(reg, n_data, ORACLE_CONSTANT_ONE)) all_ok = 0;
    if (!run_dj_case(reg, n_data, ORACLE_BALANCED)) all_ok = 0;

    double end_time = get_time_sec();
    printf("Total computation took: %.4f seconds\n", end_time - start_time);

    if (all_ok) {
        printf("\nSUCCESS: Correctly identified the function type.\n");
    } else {
        printf("\nFAILURE: Wrong identification!\n");
    }

    qc2_destroy_register(reg);
    qc2_destroy();
    return all_ok ? 0 : 1;
}
