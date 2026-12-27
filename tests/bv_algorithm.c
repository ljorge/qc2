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

static int run_bv_case(Qc2Register *reg, int n_data, const int *secret, const char *label) {
    qc2_reset(reg);

    // 1. Initialize ancilla to |-> and data qubits to |+>
    qc2_pauli_x(reg, n_data);
    qc2_hadamard(reg, n_data);
    for (int i = 0; i < n_data; i++) {
        qc2_hadamard(reg, i);
    }

    // 2. Oracle
    for (int i = 0; i < n_data; i++) {
        if (secret[i] == 1) {
            qc2_cnot(reg, i, n_data);
        }
    }

    // 3. Interference
    for (int i = 0; i < n_data; i++) {
        qc2_hadamard(reg, i);
    }

    // 4. Measure data qubits
    int ok = 1;
    printf("[%s] Secret: ", label);
    for (int i = 0; i < n_data; i++) printf("%d", secret[i]);
    printf(" | Measured: ");
    for (int i = 0; i < n_data; i++) {
        int m = qc2_measure(reg, i);
        printf("%d", m);
        if (m != secret[i]) ok = 0;
    }
    printf(" -> %s\n", ok ? "PASS" : "FAIL");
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
    int *secret_s = malloc((size_t)n_data * sizeof(int));
    if (!secret_s) {
        fprintf(stderr, "Failed to allocate secret array.\n");
        qc2_destroy();
        return 1;
    }

    printf("Bernstein-Vazirani Algorithm for %d qubits (%d data + 1 ancilla)\n", n_total, n_data);

    double start_time = get_time_sec();
    Qc2Register *reg = qc2_create_register(n_total);
    if (!reg) {
        fprintf(stderr, "Failed to allocate register.\n");
        free(secret_s);
        qc2_destroy();
        return 1;
    }

    int all_ok = 1;

    // Case 1: All zeros
    for (int i = 0; i < n_data; i++) secret_s[i] = 0;
    if (!run_bv_case(reg, n_data, secret_s, "all-zeros")) all_ok = 0;

    // Case 2: All ones
    for (int i = 0; i < n_data; i++) secret_s[i] = 1;
    if (!run_bv_case(reg, n_data, secret_s, "all-ones ")) all_ok = 0;

    // Case 3: Random secret
    srand((unsigned int)time(NULL));
    for (int i = 0; i < n_data; i++) secret_s[i] = rand() % 2;
    if (!run_bv_case(reg, n_data, secret_s, "random   ")) all_ok = 0;

    double end_time = get_time_sec();
    printf("Total computation took: %.4f seconds\n", end_time - start_time);

    if (all_ok) {
        printf("\nSUCCESS: The hidden string was found correctly!\n");
    } else {
        printf("\nFAILURE: Measured string does not match secret!\n");
    }

    qc2_destroy_register(reg);
    free(secret_s);
    qc2_destroy();
    return all_ok ? 0 : 1;
}
