#include "../qc2.h"

#define DEFAULT_QUBITS 8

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

static void apply_qft(QuantumRegister *reg, int n) {
    for (int i = 0; i < n; i++) {
        q_hadamard(reg, i);
        for (int j = i + 1; j < n; j++) {
            int k = j - i + 1;
            qfloat angle = Q_PI / (qfloat)(1 << (k - 1));
            q_cp(reg, j, i, angle);
        }
    }
    for (int i = 0; i < n / 2; i++) {
        q_swap(reg, i, n - 1 - i);
    }
}

static void apply_inverse_qft(QuantumRegister *reg, int n) {
    for (int i = 0; i < n / 2; i++) {
        q_swap(reg, i, n - 1 - i);
    }
    for (int i = n - 1; i >= 0; i--) {
        for (int j = n - 1; j > i; j--) {
            int k = j - i + 1;
            qfloat angle = -Q_PI / (qfloat)(1 << (k - 1));
            q_cp(reg, j, i, angle);
        }
        q_hadamard(reg, i);
    }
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
    }

    printf("QFT Verification Test for %d qubits\n", n_qubits);

    QuantumRegister *reg = create_register(n_qubits);
    if (!reg) {
        fprintf(stderr, "Failed to allocate register.\n");
        qc2_destroy();
        return 1;
    }

    int *expected = malloc((size_t)n_qubits * sizeof(int));
    if (!expected) {
        fprintf(stderr, "Failed to allocate expected array.\n");
        destroy_register(reg);
        qc2_destroy();
        return 1;
    }

    int success = 1;
    double start_time = get_time_sec();

    // Test 1: QFT|0...0> produces uniform superposition 1/sqrt(dim)
    qc2_reset(reg);
    apply_qft(reg, n_qubits);
    (void)get_prob_one(reg, 0); // Sync OpenCL host memory if enabled
    qfloat expected_amp = Q_1_0 / Q_SQRT((qfloat)reg->dim);
    int test1_ok = 1;
    for (size_t i = 0; i < reg->dim; i++) {
        if (Q_ABS(Q_CREAL(reg->amplitudes[i]) - expected_amp) > Q_TEST_TOLERANCE ||
            Q_ABS(Q_CIMAG(reg->amplitudes[i])) > Q_TEST_TOLERANCE) {
            test1_ok = 0;
            break;
        }
    }
    printf("1. QFT|0...0> uniform superposition: %s\n", test1_ok ? "PASS" : "FAIL");
    if (!test1_ok) success = 0;

    // Test 2: QFT^-1 * QFT on alternating basis state |1010...>
    qc2_reset(reg);
    for (int i = 0; i < n_qubits; i += 2) {
        q_pauli_x(reg, i);
    }
    for (int i = 0; i < n_qubits; i++) {
        expected[i] = (i % 2 == 0) ? 1 : 0;
    }
    QuantumRegister *snap_basis = q_copy(reg);
    apply_qft(reg, n_qubits);
    apply_inverse_qft(reg, n_qubits);
    int test2_ok = 1;
    if (snap_basis) {
        qfloat fid = q_fidelity(reg, snap_basis);
        if (fid < Q_1_0 - Q_TEST_TOLERANCE) test2_ok = 0;
        printf("2. QFT^-1 * QFT basis fidelity: %.4" Q_FMT "\n", fid);
        destroy_register(snap_basis);
    } else {
        test2_ok = 0;
    }
    printf("   Result:   ");
    for (int i = 0; i < n_qubits; i++) {
        int m = measure(reg, i);
        printf("%d", m);
        if (m != expected[i]) test2_ok = 0;
    }
    printf("\n   Expected: ");
    for (int i = 0; i < n_qubits; i++) printf("%d", expected[i]);
    printf(" -> %s\n", test2_ok ? "PASS" : "FAIL");
    if (!test2_ok) success = 0;

    // Test 3: QFT^-1 * QFT on superposed + phased state
    qc2_reset(reg);
    for (int i = 0; i < n_qubits; i++) q_hadamard(reg, i);
    for (int i = 0; i < n_qubits; i += 2) q_t_gate(reg, i);
    QuantumRegister *snap_sup = q_copy(reg);
    int test3_ok = 0;
    if (snap_sup) {
        apply_qft(reg, n_qubits);
        apply_inverse_qft(reg, n_qubits);
        qfloat fid = q_fidelity(reg, snap_sup);
        test3_ok = (fid > Q_1_0 - Q_TEST_TOLERANCE);
        printf("3. QFT^-1 * QFT superposed+phased fidelity: %.4" Q_FMT " -> %s\n",
               fid, test3_ok ? "PASS" : "FAIL");
        destroy_register(snap_sup);
    }
    if (!test3_ok) success = 0;

    double end_time = get_time_sec();
    printf("Transformations took: %.4f seconds\n", end_time - start_time);

    if (success) {
        printf("\nSUCCESS: QFT^-1 * QFT = Identity.\n");
    } else {
        printf("\nFAILURE: Did not return to initial state.\n");
    }

    free(expected);
    destroy_register(reg);
    qc2_destroy();
    return success ? 0 : 1;
}
