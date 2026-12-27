#include "qc2.h"
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#if defined(QC2_USE_OPENMP)
#include <omp.h>
#endif

#if !defined(QC2_U3_TEST_STEP_DEG)
#define QC2_U3_TEST_STEP_DEG 15
#endif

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

static int tests_passed = 0;
static int tests_failed = 0;

static void assert_prob(const Qc2Register *reg, int qubit, int target_val, qc2_float expected_prob, const char *test_name) {
    qc2_float prob = (target_val == 1) ? qc2_get_prob_one(reg, qubit) : qc2_get_prob_zero(reg, qubit);
    if (QC2_ABS(prob - expected_prob) < QC2_TEST_TOLERANCE) {
        printf("[PASS] %s: Prob(Q%d=%d) = %.2" QC2_FMT "\n", test_name, qubit, target_val, prob);
        tests_passed++;
    } else {
        printf("[FAIL] %s: Prob(Q%d=%d) = %.2" QC2_FMT " (Expected: %.2" QC2_FMT ")\n", test_name, qubit, target_val, prob, expected_prob);
        tests_failed++;
    }
}

static void assert_amp(const Qc2Register *reg, size_t idx, qc2_complex expected, const char *test_name) {
    if (!reg || idx >= reg->dim) {
        printf("[FAIL] %s: invalid register/index\n", test_name);
        tests_failed++;
        return;
    }
    // Explicitly synchronize OpenCL host buffer when GPU backend is active
    qc2_sync_host((Qc2Register *)reg);
    qc2_complex actual = reg->amplitudes[idx];
    qc2_float dre = QC2_ABS(QC2_CREAL(actual) - QC2_CREAL(expected));
    qc2_float dim = QC2_ABS(QC2_CIMAG(actual) - QC2_CIMAG(expected));
    if (dre < QC2_TEST_TOLERANCE && dim < QC2_TEST_TOLERANCE) {
        printf("[PASS] %s: Amp[%zu] = %.3" QC2_FMT " + %.3" QC2_FMT "i\n",
               test_name, idx, QC2_CREAL(actual), QC2_CIMAG(actual));
        tests_passed++;
    } else {
        printf("[FAIL] %s: Amp[%zu] = %.3" QC2_FMT " + %.3" QC2_FMT "i (Expected: %.3" QC2_FMT " + %.3" QC2_FMT "i)\n",
               test_name, idx, QC2_CREAL(actual), QC2_CIMAG(actual), QC2_CREAL(expected), QC2_CIMAG(expected));
        tests_failed++;
    }
}

static void assert_true(int condition, const char *test_name) {
    if (condition) {
        printf("[PASS] %s\n", test_name);
        tests_passed++;
    } else {
        printf("[FAIL] %s\n", test_name);
        tests_failed++;
    }
}

static void test_single_qubit_gates(void) {
    printf("\n--- Single Qubit Gates ---\n");
    const qc2_float inv_s2 = QC2_1_0 / QC2_SQRT(QC2_2_0);

    // Pauli X
    Qc2Register *r = qc2_create_register(1);
    qc2_pauli_x(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "Pauli-X (|0> -> |1>)");
    assert_amp(r, 1, qc2_cfrom_real(QC2_1_0), "Pauli-X amp");
    qc2_destroy_register(r);

    // Pauli Y (|0> -> i|1>)
    r = qc2_create_register(1);
    qc2_pauli_y(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "Pauli-Y (|0> -> |1>)");
    assert_amp(r, 1, QC2_I, "Pauli-Y amp");
    qc2_destroy_register(r);

    // Pauli Z (|1> -> -|1>)
    r = qc2_create_register(1);
    qc2_pauli_x(r, 0); // |1>
    qc2_pauli_z(r, 0); // -|1>
    assert_prob(r, 0, 1, QC2_1_0, "Pauli-Z (|1> -> -|1>) [Check Prob]");
    assert_amp(r, 1, qc2_cfrom_real(-QC2_1_0), "Pauli-Z amp");
    qc2_destroy_register(r);

    // Hadamard: H|0> = |+> and H|1> = |->
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    assert_prob(r, 0, 1, QC2_0_5, "Hadamard (|0> -> |+>)");
    assert_amp(r, 0, qc2_cfrom_real(inv_s2), "Hadamard |+> amp[0]");
    assert_amp(r, 1, qc2_cfrom_real(inv_s2), "Hadamard |+> amp[1]");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 0);
    assert_amp(r, 0, qc2_cfrom_real(inv_s2), "Hadamard |-> amp[0]");
    assert_amp(r, 1, qc2_cfrom_real(-inv_s2), "Hadamard |-> amp[1]");
    qc2_destroy_register(r);

    // Phase (S) Gate: S(|+>) = (|0> + i|1>)/sqrt(2)
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    qc2_phase(r, 0);
    assert_prob(r, 0, 1, QC2_0_5, "Phase (S) on |+>");
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, inv_s2), "Phase (S) amp[1] on |+>");
    qc2_destroy_register(r);

    // T Gate: T|1> = e^(i*pi/4)|1>, T^2 = S, T^4 = Z
    r = qc2_create_register(1);
    qc2_pauli_x(r, 0); // |1>
    qc2_t_gate(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "T Gate on |1> (Check Prob)");
    assert_amp(r, 1, QC2_CEXP(qc2_cmplx(QC2_0_0, QC2_PI_QUARTER)), "T Gate amp[1] on |1>");
    qc2_t_gate(r, 0);
    assert_amp(r, 1, QC2_I, "T^2 = S amp[1] on |1>");
    qc2_reset(r);
    qc2_hadamard(r, 0);
    for (int i = 0; i < 4; i++) qc2_t_gate(r, 0);
    qc2_hadamard(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "T^4 = Z (via H-T^4-H = X)");
    qc2_destroy_register(r);
}

static void test_rotations(void) {
    printf("\n--- Rotation Gates ---\n");
    const qc2_float inv_s2 = QC2_1_0 / QC2_SQRT(QC2_2_0);

    // RX(PI)|0> = -i|1>
    Qc2Register *r = qc2_create_register(1);
    qc2_rx(r, 0, QC2_PI);
    assert_prob(r, 0, 1, QC2_1_0, "RX(PI) similar to X");
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, -QC2_1_0), "RX(PI) amp[1] = -i");
    qc2_destroy_register(r);

    // RY(PI/2)|0> = (|0> + |1>)/sqrt(2)
    r = qc2_create_register(1);
    qc2_ry(r, 0, QC2_PI_HALF);
    assert_prob(r, 0, 1, QC2_0_5, "RY(PI/2) superposition");
    assert_amp(r, 0, qc2_cfrom_real(inv_s2), "RY(PI/2) amp[0] = 1/sqrt(2)");
    assert_amp(r, 1, qc2_cfrom_real(inv_s2), "RY(PI/2) amp[1] = 1/sqrt(2)");
    qc2_destroy_register(r);

    // RZ(PI) on |+> -> (-i|0> + i|1>)/sqrt(2) -> H -> |1>
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    qc2_rz(r, 0, QC2_PI);
    assert_amp(r, 0, qc2_cmplx(QC2_0_0, -inv_s2), "RZ(PI) on |+> amp[0] = -i/sqrt(2)");
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, inv_s2), "RZ(PI) on |+> amp[1] = i/sqrt(2)");
    qc2_hadamard(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "RZ(PI) equivalent to Z (verified via H-Z-H = X)");
    qc2_destroy_register(r);

    int steps = 360 / QC2_U3_TEST_STEP_DEG;
    int step_deg = QC2_U3_TEST_STEP_DEG;

    printf("\n[INFO] U3 Sweep (|0> input): Steps of %d degrees (%d steps per loop -> %d total tests)\n",
            step_deg, steps, steps * steps * steps);

    int step_count = 0;
    r = qc2_create_register(1);

    for (int t = 0; t < steps; t++) {
        for (int p = 0; p < steps; p++) {
            for (int l = 0; l < steps; l++) {
                qc2_float theta = (qc2_float)(t * step_deg) * (QC2_PI / QC2_180_0);
                qc2_float phi = (qc2_float)(p * step_deg) * (QC2_PI / QC2_180_0);
                qc2_float lambda = (qc2_float)(l * step_deg) * (QC2_PI / QC2_180_0);

                qc2_reset(r);
                qc2_u3(r, 0, theta, phi, lambda);
                qc2_sync_host(r); // Sync OpenCL if active

                qc2_float half_t = theta / QC2_2_0;
                qc2_complex exp_a0 = qc2_cfrom_real(QC2_COS(half_t));
                qc2_complex exp_a1 = qc2_cscale(qc2_cmplx(QC2_COS(phi), QC2_SIN(phi)), QC2_SIN(half_t));

                qc2_float err0_re = QC2_ABS(QC2_CREAL(r->amplitudes[0]) - QC2_CREAL(exp_a0));
                qc2_float err0_im = QC2_ABS(QC2_CIMAG(r->amplitudes[0]) - QC2_CIMAG(exp_a0));
                qc2_float err1_re = QC2_ABS(QC2_CREAL(r->amplitudes[1]) - QC2_CREAL(exp_a1));
                qc2_float err1_im = QC2_ABS(QC2_CIMAG(r->amplitudes[1]) - QC2_CIMAG(exp_a1));

                if (err0_re > QC2_TEST_TOLERANCE || err0_im > QC2_TEST_TOLERANCE ||
                    err1_re > QC2_TEST_TOLERANCE || err1_im > QC2_TEST_TOLERANCE) {
                    printf("[FAIL] U3|0>(%.2" QC2_FMT ", %.2" QC2_FMT ", %.2" QC2_FMT ")\n", theta, phi, lambda);
                    tests_failed++;
                } else {
                    step_count++;
                }
            }
        }
    }
    tests_passed += step_count;
    printf("[INFO] U3 |0> Parametric Sweep: %d combinations verified (amp[0] & amp[1]).\n", step_count);

    // Second sweep on |1> input (step 45 deg -> 512 combinations) to verify lambda and phi+lambda
    const int step1_deg = 45;
    const int steps1 = 360 / step1_deg;
    int step1_count = 0;

    for (int t = 0; t < steps1; t++) {
        for (int p = 0; p < steps1; p++) {
            for (int l = 0; l < steps1; l++) {
                qc2_float theta = (qc2_float)(t * step1_deg) * (QC2_PI / QC2_180_0);
                qc2_float phi = (qc2_float)(p * step1_deg) * (QC2_PI / QC2_180_0);
                qc2_float lambda = (qc2_float)(l * step1_deg) * (QC2_PI / QC2_180_0);

                qc2_reset(r);
                qc2_pauli_x(r, 0);
                qc2_u3(r, 0, theta, phi, lambda);
                qc2_sync_host(r); // Sync OpenCL if active

                qc2_float half_t = theta / QC2_2_0;
                qc2_complex exp_a0 = qc2_cscale(qc2_cmplx(QC2_COS(lambda), QC2_SIN(lambda)), -QC2_SIN(half_t));
                qc2_complex exp_a1 = qc2_cscale(qc2_cmplx(QC2_COS(phi + lambda), QC2_SIN(phi + lambda)), QC2_COS(half_t));

                qc2_float err0_re = QC2_ABS(QC2_CREAL(r->amplitudes[0]) - QC2_CREAL(exp_a0));
                qc2_float err0_im = QC2_ABS(QC2_CIMAG(r->amplitudes[0]) - QC2_CIMAG(exp_a0));
                qc2_float err1_re = QC2_ABS(QC2_CREAL(r->amplitudes[1]) - QC2_CREAL(exp_a1));
                qc2_float err1_im = QC2_ABS(QC2_CIMAG(r->amplitudes[1]) - QC2_CIMAG(exp_a1));

                if (err0_re > QC2_TEST_TOLERANCE || err0_im > QC2_TEST_TOLERANCE ||
                    err1_re > QC2_TEST_TOLERANCE || err1_im > QC2_TEST_TOLERANCE) {
                    printf("[FAIL] U3|1>(%.2" QC2_FMT ", %.2" QC2_FMT ", %.2" QC2_FMT ")\n", theta, phi, lambda);
                    tests_failed++;
                } else {
                    step1_count++;
                }
            }
        }
    }
    qc2_destroy_register(r);
    tests_passed += step1_count;
    printf("[INFO] U3 |1> Parametric Sweep: %d combinations verified (amp[0] & amp[1]).\n", step1_count);
}

static void test_multi_qubit_gates(void) {
    printf("\n--- Multi Qubit Gates ---\n");

    // CNOT: control=1 and control=0
    Qc2Register *r = qc2_create_register(2);
    qc2_pauli_x(r, 0); // Control = 1
    qc2_cnot(r, 0, 1); // Target flips to 1
    assert_prob(r, 1, 1, QC2_1_0, "CNOT (10 -> 11)");
    qc2_reset(r);
    qc2_cnot(r, 0, 1); // Control = 0
    assert_prob(r, 1, 0, QC2_1_0, "CNOT control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CZ Gate: control=1 and control=0
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0); // Control = 1
    qc2_hadamard(r, 1); // Target = +
    qc2_cz(r, 0, 1);
    qc2_hadamard(r, 1); // Should become 1
    assert_prob(r, 1, 1, QC2_1_0, "CZ (1+ -> 1-) checked via H");
    qc2_reset(r);
    qc2_hadamard(r, 1); // Control = 0, Target = +
    qc2_cz(r, 0, 1);
    qc2_hadamard(r, 1); // Should stay 0
    assert_prob(r, 1, 0, QC2_1_0, "CZ control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // SWAP
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0); // Q0=1, Q1=0
    qc2_swap(r, 0, 1);
    assert_prob(r, 0, 0, QC2_1_0, "SWAP Q0 (1->0)");
    assert_prob(r, 1, 1, QC2_1_0, "SWAP Q1 (0->1)");
    qc2_destroy_register(r);

    // Controlled-Y: control=1 (amp[3] = i) and control=0
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0); // Control = 1
    qc2_cy(r, 0, 1);
    assert_prob(r, 1, 1, QC2_1_0, "CY (10 -> 11) [i|1>]");
    assert_amp(r, 3, QC2_I, "CY amp[3] = i");
    qc2_reset(r);
    qc2_cy(r, 0, 1); // Control = 0
    assert_prob(r, 1, 0, QC2_1_0, "CY control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CCNOT (Toffoli): both controls=1 and one control=0
    r = qc2_create_register(3);
    qc2_pauli_x(r, 0);
    qc2_pauli_x(r, 1);
    qc2_ccnot(r, 0, 1, 2); // 110 -> 111
    assert_prob(r, 2, 1, QC2_1_0, "Toffoli (110 -> 111)");
    qc2_reset(r);
    qc2_pauli_x(r, 0); // only control1 = 1
    qc2_ccnot(r, 0, 1, 2);
    assert_prob(r, 2, 0, QC2_1_0, "Toffoli (100 -> 100) unchanged");
    qc2_destroy_register(r);
}

static void print_test_metrics(double start_time, double end_time) {
    double time_spent = end_time - start_time;

    printf("\n--- Configuration Flags ---\n");
    #if defined(QC2_COMPILER_NAME)
        printf("Compiler: %s\n", QC2_COMPILER_NAME);
    #else
        printf("Compiler: Unknown\n");
    #endif

    #if defined(QC2_USE_FLOAT)
        printf("QC2_USE: FLOAT\n");
    #elif defined(QC2_USE_DOUBLE)
        printf("QC2_USE: DOUBLE\n");
    #elif defined(QC2_USE_LONG_DOUBLE)
        printf("QC2_USE: LONG_DOUBLE\n");
    #endif
    printf("sizeof(qc2_float): %zu\n", sizeof(qc2_float));

    #if defined(QC2_USE_OPENMP)
        printf("QC2_USE_OPENMP: Yes\n");
    #else
        printf("QC2_USE_OPENMP: No\n");
    #endif

    #if defined(QC2_USE_OPENCL)
        printf("QC2_USE_OPENCL: Yes\n");
        #if defined(CL_TARGET_OPENCL_VERSION)
            printf("CL_TARGET_OPENCL_VERSION: %d\n", CL_TARGET_OPENCL_VERSION);
        #endif
    #else
        printf("QC2_USE_OPENCL: No\n");
    #endif

    #if defined(QC2_ALIGNED_MEMORY)
        printf("QC2_ALIGNED_MEMORY: Yes\n");
    #else
        printf("QC2_ALIGNED_MEMORY: No\n");
    #endif

    #if defined(QC2_USE_TRIG_TABLES)
        printf("QC2_USE_TRIG_TABLES: Yes\n");
    #else
        printf("QC2_USE_TRIG_TABLES: No\n");
    #endif

    printf("QC2_U3_TEST_STEP_DEG: %d\n", QC2_U3_TEST_STEP_DEG);

    printf("\n--- Test Suite Metrics ---\n");
    printf("Execution Time: %.4f seconds\n", time_spent);
    printf("--------------------------\n");
}

static void test_new_single_qubit_gates(void) {
    printf("\n--- New Single Qubit Gates ---\n");
    const qc2_float inv_s2 = QC2_1_0 / QC2_SQRT(QC2_2_0);

    // Identity gate
    Qc2Register *r = qc2_create_register(1);
    qc2_identity(r, 0);
    assert_prob(r, 0, 0, QC2_1_0, "Identity on |0>");
    qc2_pauli_x(r, 0);
    qc2_identity(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "Identity on |1>");
    qc2_destroy_register(r);

    // sqrt(X) - Square root of NOT
    r = qc2_create_register(1);
    qc2_sqrt_x(r, 0);
    qc2_sqrt_x(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "sqrt(X)^2 = X");
    qc2_destroy_register(r);

    // sqrt(Y) - Square root of Y
    r = qc2_create_register(1);
    qc2_sqrt_y(r, 0);
    assert_amp(r, 0, qc2_cmplx(QC2_0_5, QC2_0_5), "sqrt(Y) on |0> amp[0]");
    assert_amp(r, 1, qc2_cmplx(QC2_0_5, QC2_0_5), "sqrt(Y) on |0> amp[1]");
    assert_prob(r, 0, 0, QC2_0_5, "sqrt(Y) on |0> P(0)");
    assert_prob(r, 0, 1, QC2_0_5, "sqrt(Y) on |0> P(1)");
    qc2_sqrt_y(r, 0);
    assert_amp(r, 0, qc2_cmplx(QC2_0_0, QC2_0_0), "sqrt(Y)^2 on |0> amp[0]");
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, QC2_1_0), "sqrt(Y)^2 on |0> = i|1>");
    assert_prob(r, 0, 1, QC2_1_0, "sqrt(Y)^2 on |0> P(1)");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_sqrt_y(r, 0);
    assert_amp(r, 0, qc2_cmplx(-QC2_0_5, -QC2_0_5), "sqrt(Y) on |1> amp[0]");
    assert_amp(r, 1, qc2_cmplx(QC2_0_5, QC2_0_5), "sqrt(Y) on |1> amp[1]");
    qc2_sqrt_y(r, 0);
    assert_amp(r, 0, qc2_cmplx(QC2_0_0, -QC2_1_0), "sqrt(Y)^2 on |1> = -i|0>");
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, QC2_0_0), "sqrt(Y)^2 on |1> amp[1]");
    assert_prob(r, 0, 0, QC2_1_0, "sqrt(Y)^2 on |1> P(0)");
    qc2_reset(r);
    qc2_hadamard(r, 0);
    for (int i = 0; i < 4; i++) qc2_sqrt_y(r, 0);
    qc2_hadamard(r, 0);
    assert_prob(r, 0, 0, QC2_1_0, "sqrt(Y)^4 = I on |+>");
    assert_true(qc2_sqrt_y(NULL, 0) == 0, "qc2_sqrt_y(NULL, 0) == 0");
    assert_true(qc2_sqrt_y(r, -1) == 0, "qc2_sqrt_y(r, -1) == 0");
    assert_true(qc2_sqrt_y(r, 1) == 0, "qc2_sqrt_y(r, 1) == 0");
    qc2_destroy_register(r);

    // sqrt(Z) - Square root of Z (equivalent to S gate)
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    qc2_sqrt_z(r, 0);
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, inv_s2), "sqrt(Z) phase on |+>");
    qc2_sqrt_z(r, 0);
    qc2_hadamard(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "sqrt(Z)^2 = Z (via H-Z-H = X)");
    qc2_destroy_register(r);

    // U1 gate (phase)
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    qc2_u1(r, 0, QC2_PI);
    assert_amp(r, 1, qc2_cfrom_real(-inv_s2), "U1(PI) on |+> amp[1] = -1/sqrt(2)");
    qc2_hadamard(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "U1(PI) = Z (via H-Z-H = X)");
    qc2_reset(r);
    qc2_hadamard(r, 0);
    qc2_u1(r, 0, QC2_PI_HALF);
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, inv_s2), "U1(PI/2) on |+> amp[1] = i/sqrt(2)");
    qc2_destroy_register(r);

    // P and P dagger gates
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    qc2_phase(r, 0);
    assert_prob(r, 0, 1, QC2_0_5, "P on |+>");
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, inv_s2), "P amp[1] on |+>");
    qc2_p_dagger(r, 0);
    qc2_hadamard(r, 0);
    assert_prob(r, 0, 0, QC2_1_0, "P * P_dagger = I");
    qc2_destroy_register(r);

    // qc2_p wrapper
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    qc2_p(r, 0);
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, inv_s2), "qc2_p wrapper phase on |+>");
    qc2_destroy_register(r);

    // qc2_p_dagger phase
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    qc2_p_dagger(r, 0);
    assert_prob(r, 0, 1, QC2_0_5, "P_dagger on |+>");
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, -inv_s2), "P_dagger amp[1] on |+>");
    qc2_destroy_register(r);

    // U2(pi/2, pi) on |0> and |1>
    r = qc2_create_register(1);
    qc2_u2(r, 0, QC2_PI_HALF, QC2_PI);
    assert_amp(r, 0, qc2_cfrom_real(inv_s2), "U2(pi/2, pi)|0> amp[0]");
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, inv_s2), "U2(pi/2, pi)|0> amp[1]");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_u2(r, 0, QC2_PI_HALF, QC2_PI);
    assert_amp(r, 0, qc2_cfrom_real(inv_s2), "U2(pi/2, pi)|1> amp[0]");
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, -inv_s2), "U2(pi/2, pi)|1> amp[1]");
    qc2_destroy_register(r);

    // Walsh-Hadamard - verify uniform superposition |++>
    r = qc2_create_register(2);
    qc2_walsh(r);
    assert_prob(r, 0, 1, QC2_0_5, "Walsh(2) - Q0 prob");
    assert_prob(r, 1, 1, QC2_0_5, "Walsh(2) - Q1 prob");
    qc2_destroy_register(r);
}

static void test_controlled_gates_new(void) {
    printf("\n--- New Controlled Gates ---\n");
    const qc2_float inv_s2 = QC2_1_0 / QC2_SQRT(QC2_2_0);

    // CP - Controlled Phase
    Qc2Register *r = qc2_create_register(2);
    qc2_pauli_x(r, 0); // Control = 1
    qc2_hadamard(r, 1); // Target = |+>
    qc2_cp(r, 0, 1, QC2_PI_HALF);
    assert_amp(r, 1, qc2_cfrom_real(inv_s2), "CP(PI/2) on |1+> amp[1]");
    assert_amp(r, 3, qc2_cmplx(QC2_0_0, inv_s2), "CP(PI/2) on |1+> amp[3]");
    qc2_reset(r);
    qc2_hadamard(r, 1); // Control = 0, Target = |+>
    qc2_cp(r, 0, 1, QC2_PI);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 0, QC2_1_0, "CP control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CH - Controlled Hadamard
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_ch(r, 0, 1);
    assert_prob(r, 1, 1, QC2_0_5, "CH on |10>");
    qc2_reset(r);
    qc2_ch(r, 0, 1); // Control = 0
    assert_prob(r, 1, 0, QC2_1_0, "CH control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CS - Controlled Phase S (amp[3]=i/sqrt(2), CS^2=CZ, CS^4=I)
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 1);
    qc2_cs(r, 0, 1);
    assert_amp(r, 3, qc2_cmplx(QC2_0_0, inv_s2), "CS on |1+> amp[3] = i/sqrt(2)");
    qc2_cs(r, 0, 1);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 1, QC2_1_0, "CS^2 = CZ");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 1);
    for (int i = 0; i < 4; i++) qc2_cs(r, 0, 1);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 0, QC2_1_0, "CS^4 = I");
    qc2_reset(r);
    qc2_hadamard(r, 1);
    qc2_cs(r, 0, 1);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 0, QC2_1_0, "CS control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CT - Controlled T (CT^4 = CZ, CT^8 = I, control=0 unchanged)
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 1);
    for (int i = 0; i < 4; i++) qc2_ct(r, 0, 1);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 1, QC2_1_0, "CT^4 = CZ");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 1);
    for (int i = 0; i < 8; i++) qc2_ct(r, 0, 1);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 0, QC2_1_0, "CT^8 = I");
    qc2_reset(r);
    qc2_hadamard(r, 1);
    qc2_ct(r, 0, 1);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 0, QC2_1_0, "CT control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CRX, CRY, CRZ (control=1 and control=0)
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_crx(r, 0, 1, QC2_PI);
    assert_prob(r, 1, 1, QC2_1_0, "CRX(PI)");
    qc2_reset(r);
    qc2_crx(r, 0, 1, QC2_PI);
    assert_prob(r, 1, 0, QC2_1_0, "CRX control=0 leaves target unchanged");
    qc2_destroy_register(r);

    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_cry(r, 0, 1, QC2_PI);
    assert_prob(r, 1, 1, QC2_1_0, "CRY(PI)");
    qc2_reset(r);
    qc2_cry(r, 0, 1, QC2_PI);
    assert_prob(r, 1, 0, QC2_1_0, "CRY control=0 leaves target unchanged");
    qc2_destroy_register(r);

    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 1);
    qc2_crz(r, 0, 1, QC2_PI);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 1, QC2_1_0, "CRZ(PI)");
    qc2_reset(r);
    qc2_hadamard(r, 1);
    qc2_crz(r, 0, 1, QC2_PI);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 0, QC2_1_0, "CRZ control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CU1 (control=1 and control=0)
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 1);
    qc2_cu1(r, 0, 1, QC2_PI_HALF);
    assert_amp(r, 3, qc2_cmplx(QC2_0_0, inv_s2), "CU1(PI/2) on |1+> amp[3] matches CP");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 1);
    qc2_cu1(r, 0, 1, QC2_PI);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 1, QC2_1_0, "CU1(PI) acts as CZ");
    qc2_reset(r);
    qc2_hadamard(r, 1);
    qc2_cu1(r, 0, 1, QC2_PI);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 0, QC2_1_0, "CU1 control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CU2 (wrapper delegating to CU(PI/2, phi, lambda, 0))
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_cu2(r, 0, 1, QC2_0_0, QC2_PI);
    assert_amp(r, 1, qc2_cfrom_real(inv_s2), "CU2(0, PI) on |10> amp[1] = 1/sqrt(2)");
    assert_amp(r, 3, qc2_cfrom_real(inv_s2), "CU2(0, PI) on |10> amp[3] = 1/sqrt(2)");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_cu2(r, 0, 1, QC2_PI_HALF, QC2_PI);
    assert_amp(r, 1, qc2_cfrom_real(inv_s2), "CU2(PI/2, PI) on |10> amp[1] = 1/sqrt(2)");
    assert_amp(r, 3, qc2_cmplx(QC2_0_0, inv_s2), "CU2(PI/2, PI) on |10> amp[3] = i/sqrt(2)");
    qc2_reset(r);
    qc2_cu2(r, 0, 1, QC2_PI_HALF, QC2_PI);
    assert_prob(r, 1, 0, QC2_1_0, "CU2 control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CU3 (wrapper delegating to CU(theta, phi, lambda, 0))
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_cu3(r, 0, 1, QC2_PI, QC2_0_0, QC2_PI);
    assert_prob(r, 1, 1, QC2_1_0, "CU3(PI, 0, PI) acts as CNOT");
    assert_amp(r, 3, qc2_cfrom_real(QC2_1_0), "CU3(PI, 0, PI) on |10> amp[3] = 1");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_cu3(r, 0, 1, QC2_PI_HALF, QC2_0_0, QC2_PI);
    assert_amp(r, 1, qc2_cfrom_real(inv_s2), "CU3(PI/2, 0, PI) on |10> amp[1] = 1/sqrt(2)");
    assert_amp(r, 3, qc2_cfrom_real(inv_s2), "CU3(PI/2, 0, PI) on |10> amp[3] = 1/sqrt(2)");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 1);
    qc2_cu3(r, 0, 1, QC2_0_0, QC2_0_0, QC2_PI_HALF);
    assert_amp(r, 3, qc2_cmplx(QC2_0_0, inv_s2), "CU3(0, 0, PI/2) on |1+> matches CU1(PI/2)");
    qc2_reset(r);
    qc2_cu3(r, 0, 1, QC2_PI, QC2_0_0, QC2_PI);
    assert_prob(r, 1, 0, QC2_1_0, "CU3 control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CU (4-parameter universal controlled unitary with gamma phase kickback)
    r = qc2_create_register(2);
    qc2_hadamard(r, 0);
    qc2_cu(r, 0, 1, QC2_0_0, QC2_0_0, QC2_0_0, QC2_PI);
    qc2_hadamard(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "CU(0,0,0,PI) phase kickback flips Q0");
    assert_amp(r, 1, qc2_cfrom_real(QC2_1_0), "CU(0,0,0,PI) phase kickback amp[1] = 1");
    qc2_reset(r);
    Qc2Register *r_ref = qc2_create_register(2);
    qc2_hadamard(r, 0);
    qc2_hadamard(r, 1);
    qc2_hadamard(r_ref, 0);
    qc2_hadamard(r_ref, 1);
    qc2_cu(r, 0, 1, QC2_0_0, QC2_0_0, QC2_PI_HALF, -QC2_PI_QUARTER);
    qc2_crz(r_ref, 0, 1, QC2_PI_HALF);
    assert_true(QC2_ABS(qc2_fidelity(r, r_ref) - QC2_1_0) < QC2_TEST_TOLERANCE,
                "CU(0,0,PI/2,-PI/4) matches CRZ(PI/2) fidelity == 1.0");
    qc2_sync_host(r_ref);
    assert_amp(r, 1, r_ref->amplitudes[1], "CU matches CRZ(PI/2) amp[1]");
    assert_amp(r, 3, r_ref->amplitudes[3], "CU matches CRZ(PI/2) amp[3]");
    assert_true(qc2_cu(r, 0, 0, QC2_0_0, QC2_0_0, QC2_0_0, QC2_0_0) == 0, "qc2_cu(0, 0) == 0");
    assert_true(qc2_cu2(r, 0, 0, QC2_0_0, QC2_0_0) == 0, "qc2_cu2(0, 0) == 0");
    assert_true(qc2_cu3(r, 0, 0, QC2_0_0, QC2_0_0, QC2_0_0) == 0, "qc2_cu3(0, 0) == 0");
    qc2_destroy_register(r_ref);
    qc2_destroy_register(r);

    // CZ_EQUIV
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 1);
    qc2_cz_equiv(r, 0, 1);
    qc2_hadamard(r, 1);
    assert_prob(r, 1, 1, QC2_1_0, "CZ_EQUIV acts as CZ");
    qc2_destroy_register(r);
}

static void test_two_qubit_rotation_gates(void) {
    printf("\n--- Two-Qubit Rotation Gates ---\n");
    const qc2_float inv_s2 = QC2_1_0 / QC2_SQRT(QC2_2_0);

    // iSWAP: Q0=1, Q1=0 (index 1) -> i * |Q1=1, Q0=0> (index 2)
    Qc2Register *r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_iswap(r, 0, 1);
    assert_prob(r, 0, 0, QC2_1_0, "iSWAP Q0 (1->0)");
    assert_prob(r, 1, 1, QC2_1_0, "iSWAP Q1 (0->1)");
    assert_amp(r, 2, QC2_I, "iSWAP amp[2] = i");
    qc2_destroy_register(r);

    // sqrt(CNOT): control=1 and control=0
    r = qc2_create_register(2);
    qc2_pauli_x(r, 0);
    qc2_sqrt_cnot(r, 0, 1);
    qc2_sqrt_cnot(r, 0, 1);
    assert_prob(r, 1, 1, QC2_1_0, "sqrt(CNOT)^2 = CNOT");
    qc2_reset(r);
    qc2_sqrt_cnot(r, 0, 1);
    assert_prob(r, 1, 0, QC2_1_0, "sqrt(CNOT) control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // RXX(PI)|00> = -i|11>, RXX(PI/2)|00> = (|00> - i|11>)/sqrt(2)
    r = qc2_create_register(2);
    qc2_rxx(r, 0, 1, QC2_PI);
    assert_prob(r, 0, 1, QC2_1_0, "RXX(PI) on |00> Q0=1");
    assert_prob(r, 1, 1, QC2_1_0, "RXX(PI) on |00> Q1=1");
    assert_amp(r, 3, qc2_cmplx(QC2_0_0, -QC2_1_0), "RXX(PI) on |00> amp[3] = -i");
    qc2_reset(r);
    qc2_rxx(r, 0, 1, QC2_PI_HALF);
    assert_amp(r, 0, qc2_cfrom_real(inv_s2), "RXX(PI/2) on |00> amp[0]");
    assert_amp(r, 3, qc2_cmplx(QC2_0_0, -inv_s2), "RXX(PI/2) on |00> amp[3]");
    qc2_destroy_register(r);

    // RYY(PI)|00> = i|11>, RYY(PI/2)|00> = (|00> + i|11>)/sqrt(2)
    r = qc2_create_register(2);
    qc2_ryy(r, 0, 1, QC2_PI);
    assert_prob(r, 0, 1, QC2_1_0, "RYY(PI) on |00> Q0=1");
    assert_prob(r, 1, 1, QC2_1_0, "RYY(PI) on |00> Q1=1");
    assert_amp(r, 3, QC2_I, "RYY(PI) on |00> amp[3] = i");
    qc2_reset(r);
    qc2_ryy(r, 0, 1, QC2_PI_HALF);
    assert_amp(r, 0, qc2_cfrom_real(inv_s2), "RYY(PI/2) on |00> amp[0]");
    assert_amp(r, 3, qc2_cmplx(QC2_0_0, inv_s2), "RYY(PI/2) on |00> amp[3]");
    qc2_destroy_register(r);

    // RZZ(PI/2)|++> verifies relative phases across all 4 amplitudes
    r = qc2_create_register(2);
    qc2_hadamard(r, 0);
    qc2_hadamard(r, 1);
    qc2_rzz(r, 0, 1, QC2_PI_HALF);
    qc2_complex em = qc2_cscale(QC2_CEXP(qc2_cmplx(QC2_0_0, -QC2_PI_QUARTER)), QC2_0_5);
    qc2_complex ep = qc2_cscale(QC2_CEXP(qc2_cmplx(QC2_0_0, QC2_PI_QUARTER)), QC2_0_5);
    assert_amp(r, 0, em, "RZZ(PI/2) on |++> amp[0]");
    assert_amp(r, 1, ep, "RZZ(PI/2) on |++> amp[1]");
    assert_amp(r, 2, ep, "RZZ(PI/2) on |++> amp[2]");
    assert_amp(r, 3, em, "RZZ(PI/2) on |++> amp[3]");
    qc2_destroy_register(r);

    // ECR - unified |qubit1, qubit2> ordering
    r = qc2_create_register(2);
    qc2_pauli_x(r, 1); // Start at |qubit1=1, qubit2=0>
    qc2_ecr(r, 1, 0);
    assert_prob(r, 1, 0, QC2_1_0, "ECR(1,0) on |10> flips Q1 completely to 0");
    assert_prob(r, 0, 1, QC2_0_5, "ECR(1,0) on |10> superposes Q0");
    qc2_destroy_register(r);

    r = qc2_create_register(2);
    qc2_pauli_x(r, 1); // Start at |qubit1=0, qubit2=1>
    qc2_ecr(r, 0, 1);
    assert_prob(r, 0, 1, QC2_1_0, "ECR(0,1) on |01> flips Q0 completely to 1");
    assert_prob(r, 1, 1, QC2_0_5, "ECR(0,1) on |01> superposes Q1");
    assert_amp(r, 1, qc2_cmplx(QC2_0_0, -inv_s2), "ECR(0,1) on |01> amp[1]");
    assert_amp(r, 3, qc2_cfrom_real(inv_s2), "ECR(0,1) on |01> amp[3]");
    qc2_destroy_register(r);

    r = qc2_create_register(2);
    qc2_pauli_x(r, 0); // Start at |qubit1=0, qubit2=1>
    qc2_ecr(r, 1, 0);
    assert_prob(r, 1, 1, QC2_1_0, "ECR(1,0) on |01> flips Q1 completely to 1");
    assert_prob(r, 0, 1, QC2_0_5, "ECR(1,0) on |01> superposes Q0");
    qc2_destroy_register(r);
}

static void test_three_qubit_gates_new(void) {
    printf("\n--- New Three-Qubit Gates ---\n");
    const qc2_float inv_s2 = QC2_1_0 / QC2_SQRT(QC2_2_0);

    // Fredkin (CSWAP) - control=0 (no change)
    Qc2Register *r = qc2_create_register(3);
    qc2_pauli_x(r, 2);
    qc2_fredkin(r, 0, 1, 2);
    assert_prob(r, 2, 1, QC2_1_0, "Fredkin control=0");
    qc2_destroy_register(r);

    // Fredkin (CSWAP) - control=1 (swaps 01 to 10)
    r = qc2_create_register(3);
    qc2_pauli_x(r, 0);
    qc2_pauli_x(r, 2);
    qc2_fredkin(r, 0, 1, 2);
    assert_prob(r, 1, 1, QC2_1_0, "Fredkin control=1 swaps |01> to |10>");
    assert_prob(r, 2, 0, QC2_1_0, "Fredkin control=1 swaps |01> to |10>");
    qc2_destroy_register(r);

    // Fredkin (CSWAP) - unsorted qubits (control=1, target1=2, target2=0)
    r = qc2_create_register(3);
    qc2_pauli_x(r, 1);
    qc2_pauli_x(r, 2);
    qc2_fredkin(r, 1, 2, 0);
    assert_prob(r, 0, 1, QC2_1_0, "Fredkin(1,2,0) swaps Q2 to Q0 (Q0=1)");
    assert_prob(r, 2, 0, QC2_1_0, "Fredkin(1,2,0) swaps Q2 to Q0 (Q2=0)");
    qc2_destroy_register(r);

    // CCZ - phase flip on |11+> and control=0 unchanged
    r = qc2_create_register(3);
    qc2_pauli_x(r, 0);
    qc2_pauli_x(r, 1);
    qc2_hadamard(r, 2);
    qc2_ccz(r, 0, 1, 2);
    qc2_hadamard(r, 2);
    assert_prob(r, 2, 1, QC2_1_0, "CCZ flips phase on |11+>");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 2);
    qc2_ccz(r, 0, 1, 2);
    qc2_hadamard(r, 2);
    assert_prob(r, 2, 0, QC2_1_0, "CCZ control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // CCZ^2 = I
    r = qc2_create_register(3);
    qc2_pauli_x(r, 0);
    qc2_pauli_x(r, 1);
    qc2_pauli_x(r, 2);
    qc2_ccz(r, 0, 1, 2);
    qc2_ccz(r, 0, 1, 2);
    assert_prob(r, 2, 1, QC2_1_0, "CCZ^2 = I");
    qc2_destroy_register(r);

    // CCP(PI) = CCZ and control=0 unchanged
    r = qc2_create_register(3);
    qc2_pauli_x(r, 0);
    qc2_pauli_x(r, 1);
    qc2_hadamard(r, 2);
    qc2_ccp(r, 0, 1, 2, QC2_PI);
    qc2_hadamard(r, 2);
    assert_prob(r, 2, 1, QC2_1_0, "CCP(PI) acts as CCZ");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 2);
    qc2_ccp(r, 0, 1, 2, QC2_PI);
    qc2_hadamard(r, 2);
    assert_prob(r, 2, 0, QC2_1_0, "CCP control=0 leaves target unchanged");
    qc2_destroy_register(r);

    // Toffoli wrapper
    r = qc2_create_register(3);
    qc2_pauli_x(r, 0);
    qc2_pauli_x(r, 1);
    qc2_toffoli(r, 0, 1, 2);
    assert_prob(r, 2, 1, QC2_1_0, "Toffoli wrapper");
    qc2_destroy_register(r);

    // CCH - verify amplitudes on |110> (indices 3 and 7) and control=0 unchanged
    r = qc2_create_register(3);
    qc2_pauli_x(r, 0);
    qc2_pauli_x(r, 1);
    qc2_cch(r, 0, 1, 2);
    assert_amp(r, 3, qc2_cfrom_real(inv_s2), "CCH on |110> amp[3]");
    assert_amp(r, 7, qc2_cfrom_real(inv_s2), "CCH on |110> amp[7]");
    qc2_hadamard(r, 2);
    assert_prob(r, 2, 0, QC2_1_0, "CCH on |110> maps 0 to + and then H maps to 0");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_cch(r, 0, 1, 2);
    assert_prob(r, 2, 0, QC2_1_0, "CCH control=0 leaves target unchanged");
    qc2_destroy_register(r);
}

static void test_utilities_new(void) {
    printf("\n--- Utility Functions ---\n");
    const qc2_float inv_s2 = QC2_1_0 / QC2_SQRT(QC2_2_0);

    // qc2_normalize
    Qc2Register *r = qc2_create_register(1);
    r->amplitudes[0] = qc2_cfrom_real(QC2_2_0);
    assert_true(qc2_normalize(r) == 1, "Normalize returns 1 for norm 2");
    assert_prob(r, 0, 0, QC2_1_0, "Normalize");
    qc2_destroy_register(r);

    // qc2_normalize near-unit drift
    r = qc2_create_register(1);
    r->amplitudes[0] = qc2_cfrom_real((qc2_float)0.995);
    assert_true(qc2_normalize(r) == 1, "Normalize near-unit drift succeeds");
    assert_amp(r, 0, qc2_cfrom_real(QC2_1_0), "Normalize near-unit drift sets amp=1");
    qc2_destroy_register(r);

    // qc2_normalize small norm
    r = qc2_create_register(1);
    r->amplitudes[0] = qc2_cfrom_real((qc2_float)0.05);
    assert_true(qc2_normalize(r) == 1, "Normalize small norm succeeds");
    assert_amp(r, 0, qc2_cfrom_real(QC2_1_0), "Normalize small norm sets amp=1");
    qc2_destroy_register(r);

    // qc2_normalize zero vector
    r = qc2_create_register(1);
    r->amplitudes[0] = qc2_cfrom_real(QC2_0_0);
    assert_true(qc2_normalize(r) == 0, "Normalize zero vector returns 0");
    qc2_destroy_register(r);

    // qc2_hadamard_row
    r = qc2_create_register(2);
    qc2_hadamard_row(r, 0, 2);
    assert_prob(r, 0, 1, QC2_0_5, "Hadamard Row Q0");
    assert_prob(r, 1, 1, QC2_0_5, "Hadamard Row Q1");
    qc2_destroy_register(r);

    // qc2_copy preserves non-trivial state independently
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    Qc2Register *r_copy = qc2_copy(r);
    qc2_hadamard(r, 0);
    assert_prob(r, 0, 0, QC2_1_0, "Copy original mutated to |0>");
    assert_prob(r_copy, 0, 1, QC2_0_5, "Copy preserves |+>");
    assert_amp(r_copy, 1, qc2_cfrom_real(inv_s2), "Copy preserves amp[1]");
    qc2_destroy_register(r);
    qc2_destroy_register(r_copy);

    // qc2_fidelity: identical, orthogonal, and global phase
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    Qc2Register *r2 = qc2_create_register(1);
    qc2_hadamard(r2, 0);
    qc2_float fid = qc2_fidelity(r, r2);
    assert_true(QC2_ABS(fid - QC2_1_0) < QC2_TEST_TOLERANCE, "Fidelity(|+>, |+>) = 1.0");
    qc2_pauli_z(r2, 0);
    fid = qc2_fidelity(r, r2);
    assert_true(QC2_ABS(fid - QC2_0_0) < QC2_TEST_TOLERANCE, "Fidelity(|+>, |->) = 0.0");
    qc2_destroy_register(r);
    qc2_destroy_register(r2);

    r = qc2_create_register(1);
    qc2_pauli_x(r, 0);
    r2 = qc2_create_register(1);
    qc2_pauli_y(r2, 0);
    fid = qc2_fidelity(r, r2);
    assert_true(QC2_ABS(fid - QC2_1_0) < QC2_TEST_TOLERANCE, "Fidelity(|1>, i|1>) = 1.0");
    qc2_destroy_register(r);
    qc2_destroy_register(r2);

    // qc2_measure_partial
    r = qc2_create_register(2);
    qc2_hadamard(r, 0);
    const int qubits[1] = {0};
    qc2_float *probs = qc2_measure_partial(r, qubits, 1);
    if (probs && QC2_ABS(probs[0] - QC2_0_5) < QC2_TEST_TOLERANCE) {
        printf("[PASS] Measure partial P(0): %.2" QC2_FMT "\n", probs[0]);
        tests_passed++;
    } else {
        printf("[FAIL] Measure partial\n");
        tests_failed++;
    }
    free(probs);
    qc2_destroy_register(r);

    // qc2_measure_basis (X, Y, Z, invalid)
    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    assert_true(qc2_measure_basis(r, 0, 0) == 0, "Measure X basis on |+> == 0");
    qc2_destroy_register(r);

    r = qc2_create_register(1);
    qc2_pauli_x(r, 0);
    qc2_hadamard(r, 0);
    assert_true(qc2_measure_basis(r, 0, 0) == 1, "Measure X basis on |-> == 1");
    qc2_destroy_register(r);

    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    qc2_phase(r, 0);
    assert_true(qc2_measure_basis(r, 0, 1) == 0, "Measure Y basis on S|+> == 0");
    qc2_destroy_register(r);

    r = qc2_create_register(1);
    qc2_hadamard(r, 0);
    qc2_p_dagger(r, 0);
    assert_true(qc2_measure_basis(r, 0, 1) == 1, "Measure Y basis on S†|+> == 1");
    qc2_destroy_register(r);

    r = qc2_create_register(1);
    qc2_pauli_x(r, 0);
    assert_true(qc2_measure_basis(r, 0, 2) == 1, "Measure Z basis on |1> == 1");
    assert_true(qc2_measure_basis(r, 0, 3) == -1, "Measure invalid basis 3 returns -1");
    assert_true(qc2_measure_basis(r, 0, -1) == -1, "Measure invalid basis -1 returns -1");
    qc2_destroy_register(r);

    // qc2_partial_trace on Bell state
    r = qc2_create_register(2);
    qc2_hadamard(r, 0);
    qc2_cnot(r, 0, 1);
    const int trace_q[1] = {1};
    const int remain_q[1] = {0};
    qc2_float *pt = qc2_partial_trace(r, trace_q, 1, remain_q, 1);
    assert_true(pt && QC2_ABS(pt[0] - QC2_0_5) < QC2_TEST_TOLERANCE && QC2_ABS(pt[1] - QC2_0_5) < QC2_TEST_TOLERANCE,
                "Partial trace Bell state Q0 = {0.5, 0.5}");
    free(pt);
    qc2_destroy_register(r);

    // Negative / invalid index & bounds checks
    r = qc2_create_register(3);
    assert_true(qc2_pauli_x(r, -1) == 0, "qc2_pauli_x(-1) == 0");
    assert_true(qc2_cnot(r, -1, 0) == 0, "qc2_cnot(-1, 0) == 0");
    assert_true(qc2_swap(r, -1, -1) == 0, "qc2_swap(-1, -1) == 0");
    assert_true(qc2_ccnot(r, -1, 0, 1) == 0, "qc2_ccnot(-1, 0, 1) == 0");
    assert_true(qc2_fredkin(r, 0, -1, 2) == 0, "qc2_fredkin(0, -1, 2) == 0");
    assert_true(qc2_measure(r, -1) == -1, "qc2_measure(-1) == -1");
    assert_true(qc2_get_prob_zero(r, -1) == QC2_0_0, "qc2_get_prob_zero(-1) == 0");
    assert_true(qc2_create_register(0) == NULL, "qc2_create_register(0) == NULL");
    assert_true(qc2_create_register(64) == NULL, "qc2_create_register(64) == NULL");
    qc2_destroy_register(r);
}

static void test_lifecycle_and_aliases(void) {
    printf("\n--- Lifecycle, Measurements & Aliases ---\n");

    // qc2_measure() deterministic and Bell state collapse
    Qc2Register *r = qc2_create_register(1);
    assert_true(qc2_measure(r, 0) == 0, "qc2_measure(|0>) == 0");
    qc2_pauli_x(r, 0);
    assert_true(qc2_measure(r, 0) == 1, "qc2_measure(|1>) == 1");
    qc2_destroy_register(r);

    r = qc2_create_register(2);
    qc2_hadamard(r, 0);
    qc2_cnot(r, 0, 1);
    int m0 = qc2_measure(r, 0);
    assert_prob(r, 1, m0, QC2_1_0, "Bell collapse forces Q1 to match Q0");
    assert_true(qc2_measure(r, 1) == m0, "Bell measurement Q1 == Q0");
    qc2_destroy_register(r);

    // qc2_measure_multiple() valid and invalid index (must not collapse on error)
    r = qc2_create_register(3);
    qc2_pauli_x(r, 0);
    qc2_pauli_x(r, 2);
    const int all_q[3] = {0, 1, 2};
    int *res = qc2_measure_multiple(r, all_q, 3);
    assert_true(res != NULL && res[0] == 1 && res[1] == 0 && res[2] == 1,
                "qc2_measure_multiple(|101>) == {1, 0, 1}");
    free(res);

    qc2_reset(r);
    qc2_hadamard(r, 0);
    const int bad_q[3] = {0, -1, 2};
    int *bad_res = qc2_measure_multiple(r, bad_q, 3);
    assert_true(bad_res == NULL, "qc2_measure_multiple invalid index returns NULL");
    free(bad_res);
    assert_prob(r, 0, 1, QC2_0_5, "qc2_measure_multiple invalid index does not collapse state");
    qc2_destroy_register(r);

    // qc2_reset()
    r = qc2_create_register(3);
    qc2_walsh(r);
    qc2_reset(r);
    assert_amp(r, 0, qc2_cfrom_real(QC2_1_0), "qc2_reset restores amp[0] = 1");
    assert_prob(r, 0, 0, QC2_1_0, "qc2_reset restores Q0=0");
    assert_prob(r, 1, 0, QC2_1_0, "qc2_reset restores Q1=0");
    assert_prob(r, 2, 0, QC2_1_0, "qc2_reset restores Q2=0");
    qc2_destroy_register(r);

    // qc2_seed() reproducibility
    r = qc2_create_register(1);
    int seq1[16];
    int seq2[16];
    qc2_seed(42);
    for (int i = 0; i < 16; i++) {
        qc2_reset(r);
        qc2_hadamard(r, 0);
        seq1[i] = qc2_measure(r, 0);
    }
    qc2_seed(42);
    int same = 1;
    for (int i = 0; i < 16; i++) {
        qc2_reset(r);
        qc2_hadamard(r, 0);
        seq2[i] = qc2_measure(r, 0);
        if (seq1[i] != seq2[i]) same = 0;
    }
    assert_true(same, "qc2_seed(42) reproduces identical 16-shot sequence");
    qc2_destroy_register(r);

    // Exported gate alias wrapper functions
    r = qc2_create_register(3);
    int (*fn_i)(Qc2Register *, int) = qc2_i;
    assert_true(fn_i(r, 0) == 1, "Alias qc2_i callable via function pointer");
    assert_prob(r, 0, 0, QC2_1_0, "Alias qc2_i leaves |0> unchanged");
    int (*fn_swap_not)(Qc2Register *, int) = qc2_swap_not;
    fn_swap_not(r, 0);
    fn_swap_not(r, 0);
    assert_prob(r, 0, 1, QC2_1_0, "Alias qc2_swap_not^2 = X");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    int (*fn_sqrt_cx)(Qc2Register *, int, int) = qc2_sqrt_cx;
    fn_sqrt_cx(r, 0, 1);
    fn_sqrt_cx(r, 0, 1);
    assert_prob(r, 1, 1, QC2_1_0, "Alias qc2_sqrt_cx^2 = CNOT");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_pauli_x(r, 2);
    int (*fn_cswap)(Qc2Register *, int, int, int) = qc2_cswap;
    fn_cswap(r, 0, 1, 2);
    assert_prob(r, 1, 1, QC2_1_0, "Alias qc2_cswap swaps Q2->Q1");
    assert_prob(r, 2, 0, QC2_1_0, "Alias qc2_cswap swaps Q2->Q1 (Q2=0)");
    qc2_reset(r);
    qc2_pauli_x(r, 0);
    qc2_pauli_x(r, 1);
    int (*fn_toffoli_gate)(Qc2Register *, int, int, int) = qc2_toffoli_gate;
    fn_toffoli_gate(r, 0, 1, 2);
    assert_prob(r, 2, 1, QC2_1_0, "Alias qc2_toffoli_gate (110 -> 111)");
    qc2_destroy_register(r);
}

static void test_edge_cases_and_safety(void) {
    printf("\n--- Edge Cases & Safety Regressions ---\n");

    Qc2Register *r = qc2_create_register(3);

    // Non-finite angles must fail cleanly without crashing
    assert_true(qc2_rx(r, 0, (qc2_float)NAN) == 0, "qc2_rx(NAN) == 0");
    assert_true(qc2_ry(r, 0, (qc2_float)INFINITY) == 0, "qc2_ry(INF) == 0");
    assert_true(qc2_rz(r, 0, (qc2_float)-INFINITY) == 0, "qc2_rz(-INF) == 0");
    assert_true(qc2_u1(r, 0, (qc2_float)NAN) == 0, "qc2_u1(NAN) == 0");
    assert_true(qc2_u2(r, 0, (qc2_float)NAN, QC2_0_0) == 0, "qc2_u2(NAN, 0) == 0");
    assert_true(qc2_u3(r, 0, QC2_0_0, (qc2_float)NAN, QC2_0_0) == 0, "qc2_u3(0, NAN, 0) == 0");
    assert_true(qc2_cp(r, 0, 1, (qc2_float)INFINITY) == 0, "qc2_cp(INF) == 0");
    assert_true(qc2_crx(r, 0, 1, (qc2_float)NAN) == 0, "qc2_crx(NAN) == 0");
    assert_true(qc2_cry(r, 0, 1, (qc2_float)INFINITY) == 0, "qc2_cry(INF) == 0");
    assert_true(qc2_crz(r, 0, 1, (qc2_float)NAN) == 0, "qc2_crz(NAN) == 0");
    assert_true(qc2_cu1(r, 0, 1, (qc2_float)INFINITY) == 0, "qc2_cu1(INF) == 0");
    assert_true(qc2_cu2(r, 0, 1, (qc2_float)NAN, QC2_0_0) == 0, "qc2_cu2(NAN, 0) == 0");
    assert_true(qc2_cu2(r, 0, 1, QC2_0_0, (qc2_float)INFINITY) == 0, "qc2_cu2(0, INF) == 0");
    assert_true(qc2_cu3(r, 0, 1, (qc2_float)NAN, QC2_0_0, QC2_0_0) == 0, "qc2_cu3(NAN, 0, 0) == 0");
    assert_true(qc2_cu3(r, 0, 1, QC2_0_0, (qc2_float)INFINITY, QC2_0_0) == 0, "qc2_cu3(0, INF, 0) == 0");
    assert_true(qc2_cu3(r, 0, 1, QC2_0_0, QC2_0_0, (qc2_float)-INFINITY) == 0, "qc2_cu3(0, 0, -INF) == 0");
    assert_true(qc2_cu(r, 0, 1, (qc2_float)NAN, QC2_0_0, QC2_0_0, QC2_0_0) == 0, "qc2_cu(NAN, 0, 0, 0) == 0");
    assert_true(qc2_cu(r, 0, 1, QC2_0_0, (qc2_float)NAN, QC2_0_0, QC2_0_0) == 0, "qc2_cu(0, NAN, 0, 0) == 0");
    assert_true(qc2_cu(r, 0, 1, QC2_0_0, QC2_0_0, (qc2_float)INFINITY, QC2_0_0) == 0, "qc2_cu(0, 0, INF, 0) == 0");
    assert_true(qc2_cu(r, 0, 1, QC2_0_0, QC2_0_0, QC2_0_0, (qc2_float)-INFINITY) == 0, "qc2_cu(0, 0, 0, -INF) == 0");
    assert_true(qc2_rxx(r, 0, 1, (qc2_float)INFINITY) == 0, "qc2_rxx(INF) == 0");
    assert_true(qc2_ryy(r, 0, 1, (qc2_float)NAN) == 0, "qc2_ryy(NAN) == 0");
    assert_true(qc2_rzz(r, 0, 1, (qc2_float)INFINITY) == 0, "qc2_rzz(INF) == 0");
    assert_true(qc2_ccp(r, 0, 1, 2, (qc2_float)NAN) == 0, "qc2_ccp(NAN) == 0");

    // Extreme and tiny negative angles in trig table
    qc2_reset(r);
    assert_true(qc2_rx(r, 0, (qc2_float)-1e-20) == 1, "qc2_rx(-1e-20) succeeds");
    assert_prob(r, 0, 0, QC2_1_0, "qc2_rx(-1e-20) keeps |0>");
    qc2_reset(r);
    assert_true(qc2_rx(r, 0, (qc2_float)1000.0 * QC2_PI) == 1, "qc2_rx(1000*PI) succeeds");
    assert_prob(r, 0, 0, QC2_1_0, "qc2_rx(1000*PI) keeps |0>");

    // Signed overflow guard in qc2_hadamard_row
    assert_true(qc2_hadamard_row(r, 1, INT_MAX) == 0, "qc2_hadamard_row(1, INT_MAX) == 0");

    // Consistent qubit1 == qubit2 rejection on 2-qubit gates
    assert_true(qc2_swap(r, 0, 0) == 0, "qc2_swap(0, 0) == 0");
    assert_true(qc2_iswap(r, 0, 0) == 0, "qc2_iswap(0, 0) == 0");

    // Strict partition validation in qc2_partial_trace
    const int dup_q[2] = {0, 0};
    const int one_q[1] = {1};
    const int q0[1] = {0};
    const int q2[1] = {2};
    assert_true(qc2_partial_trace(r, dup_q, 2, one_q, 1) == NULL, "qc2_partial_trace rejects duplicates");
    assert_true(qc2_partial_trace(r, q0, 1, q0, 1) == NULL, "qc2_partial_trace rejects overlap");
    assert_true(qc2_partial_trace(r, q0, 1, q2, 1) == NULL, "qc2_partial_trace rejects incomplete partition");
    qc2_destroy_register(r);

    // Zero-norm register probabilities and measurement
    r = qc2_create_register(1);
    r->amplitudes[0] = qc2_cfrom_real(QC2_0_0);
    assert_true(qc2_get_prob_zero(r, 0) == QC2_0_0, "qc2_get_prob_zero(zero-norm) == 0");
    assert_true(qc2_get_prob_one(r, 0) == QC2_0_0, "qc2_get_prob_one(zero-norm) == 0");
    assert_true(qc2_measure(r, 0) == -1, "qc2_measure(zero-norm) == -1");
    qc2_destroy_register(r);

    // Unnormalized state measurement collapses and normalizes cleanly to unit norm
    r = qc2_create_register(1);
    r->amplitudes[0] = qc2_cfrom_real(QC2_2_0);
    r->amplitudes[1] = qc2_cfrom_real(QC2_2_0);
    int m = qc2_measure(r, 0);
    assert_true(m == 0 || m == 1, "qc2_measure(unnormalized) returns 0 or 1");
    assert_amp(r, (size_t)m, qc2_cfrom_real(QC2_1_0), "qc2_measure(unnormalized) normalizes surviving amp to 1.0");
    assert_amp(r, (size_t)(1 - m), qc2_cfrom_real(QC2_0_0), "qc2_measure(unnormalized) zeroes orthogonal amp");
    qc2_destroy_register(r);

    // Complex conjugate helper verification (exercises qc2_cconj)
    qc2_complex z = qc2_cmplx((qc2_float)3.0, (qc2_float)-4.0);
    qc2_complex zc = qc2_cconj(z);
    qc2_complex z_norm2 = qc2_cmul(z, zc);
    assert_true(QC2_ABS(QC2_CREAL(zc) - (qc2_float)3.0) < QC2_TEST_TOLERANCE &&
                QC2_ABS(QC2_CIMAG(zc) - (qc2_float)4.0) < QC2_TEST_TOLERANCE,
                "qc2_cconj(3 - 4i) == 3 + 4i");
    assert_true(QC2_ABS(QC2_CREAL(z_norm2) - (qc2_float)25.0) < QC2_TEST_TOLERANCE &&
                QC2_ABS(QC2_CIMAG(z_norm2)) < QC2_TEST_TOLERANCE,
                "z * qc2_cconj(z) == 25 + 0i");
}

static double chi_squared_stat(const int *observed, const double *probs, int k, int shots) {
    double chi2 = 0.0;
    for (int i = 0; i < k; i++) {
        double expected = (double)shots * probs[i];
        double diff = (double)observed[i] - expected;
        chi2 += (diff * diff) / expected;
    }
    return chi2;
}

static void test_measurement_statistics(void) {
    printf("\n--- Statistical Measurement Tests (Pearson chi-squared, alpha=0.001) ---\n");
    const int shots = 4000;
    const double crit_df1 = 10.828;
    const double crit_df3 = 16.266;
    qc2_seed(0x51C22026u);

    /* 1. Balanced 1q: H|0> -> P = [0.5, 0.5] */
    Qc2Register *r1 = qc2_create_register(1);
    int obs1[2] = {0, 0};
    for (int s = 0; s < shots; s++) {
        qc2_reset(r1);
        qc2_hadamard(r1, 0);
        int m = qc2_measure(r1, 0);
        if (m == 0 || m == 1) obs1[m]++;
    }
    const double p_half[2] = {0.5, 0.5};
    double chi1 = chi_squared_stat(obs1, p_half, 2, shots);
    printf("[INFO] H|0>: obs=[%d, %d], chi2=%.4f (crit=%.3f)\n", obs1[0], obs1[1], chi1, crit_df1);
    assert_true(obs1[0] + obs1[1] == shots && chi1 < crit_df1, "chi2 H|0> balanced 50/50");

    /* 2. Asymmetric 1q: RY(2*PI/3)|0> -> P = [0.25, 0.75] */
    int obs2[2] = {0, 0};
    qc2_float theta_2pi3 = (QC2_2_0 * QC2_PI) / (qc2_float)3.0;
    for (int s = 0; s < shots; s++) {
        qc2_reset(r1);
        qc2_ry(r1, 0, theta_2pi3);
        int m = qc2_measure(r1, 0);
        if (m == 0 || m == 1) obs2[m]++;
    }
    const double p_asym[2] = {0.25, 0.75};
    double chi2 = chi_squared_stat(obs2, p_asym, 2, shots);
    printf("[INFO] RY(2pi/3)|0>: obs=[%d, %d], chi2=%.4f (crit=%.3f)\n", obs2[0], obs2[1], chi2, crit_df1);
    assert_true(obs2[0] + obs2[1] == shots && chi2 < crit_df1, "chi2 RY(2pi/3)|0> 25/75");
    qc2_destroy_register(r1);

    /* 3. Asymmetric 2q product: RY(2pi/3) on Q0, RY(pi/3) on Q1 -> P = [3/16, 9/16, 1/16, 3/16] */
    Qc2Register *r2 = qc2_create_register(2);
    int obs3[4] = {0, 0, 0, 0};
    qc2_float theta_pi3 = QC2_PI / (qc2_float)3.0;
    for (int s = 0; s < shots; s++) {
        qc2_reset(r2);
        qc2_ry(r2, 0, theta_2pi3);
        qc2_ry(r2, 1, theta_pi3);
        int m0 = qc2_measure(r2, 0);
        int m1 = qc2_measure(r2, 1);
        if ((m0 == 0 || m0 == 1) && (m1 == 0 || m1 == 1)) {
            obs3[m0 | (m1 << 1)]++;
        }
    }
    const double p_2q[4] = {3.0 / 16.0, 9.0 / 16.0, 1.0 / 16.0, 3.0 / 16.0};
    double chi3 = chi_squared_stat(obs3, p_2q, 4, shots);
    printf("[INFO] 2q RY product: obs=[%d, %d, %d, %d], chi2=%.4f (crit=%.3f)\n",
           obs3[0], obs3[1], obs3[2], obs3[3], chi3, crit_df3);
    assert_true(obs3[0] + obs3[1] + obs3[2] + obs3[3] == shots && chi3 < crit_df3, "chi2 2q asymmetric product");
    qc2_destroy_register(r2);
}

static void test_gate_fusion_and_cache_blocking(void) {
    printf("\n--- Gate Fusion & CPU Cache Blocking ---\n");
    const qc2_float inv_s2 = QC2_1_0 / QC2_SQRT(QC2_2_0);
    const qc2_float angle = (qc2_float)0.7;
    const qc2_float ch = QC2_COS(angle / QC2_2_0);
    const qc2_float sh = QC2_SIN(angle / QC2_2_0);

    Qc2Gate1Q g_h = qc2_gate1q(
        qc2_cfrom_real(inv_s2), qc2_cfrom_real(inv_s2),
        qc2_cfrom_real(inv_s2), qc2_cfrom_real(-inv_s2)
    );
    Qc2Gate1Q g_t = qc2_gate1q(
        qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
        qc2_cfrom_real(QC2_0_0), qc2_cmplx(inv_s2, inv_s2)
    );
    Qc2Gate1Q g_rx = qc2_gate1q(
        qc2_cfrom_real(ch), qc2_cmplx(QC2_0_0, -sh),
        qc2_cmplx(QC2_0_0, -sh), qc2_cfrom_real(ch)
    );
    Qc2Gate1Q g_s = qc2_gate1q(
        qc2_cfrom_real(QC2_1_0), qc2_cfrom_real(QC2_0_0),
        qc2_cfrom_real(QC2_0_0), qc2_cmplx(QC2_0_0, QC2_1_0)
    );

    /* 1. Pairwise qc2_fuse_1q vs sequential H -> T -> RX(0.7) -> S */
    Qc2Register *ref = qc2_create_register(1);
    Qc2Register *fused = qc2_create_register(1);
    qc2_hadamard(ref, 0);
    qc2_t_gate(ref, 0);
    qc2_rx(ref, 0, angle);
    qc2_phase(ref, 0);
    qc2_sync_host(ref);

    Qc2Gate1Q u = qc2_fuse_1q(qc2_fuse_1q(g_h, g_t), qc2_fuse_1q(g_rx, g_s));
    assert_true(qc2_apply_1q_matrix(fused, 0, u) == 1, "qc2_apply_1q_matrix(fused) succeeds");
    assert_true(QC2_ABS(qc2_fidelity(ref, fused) - QC2_1_0) < QC2_TEST_TOLERANCE,
                "fused 1q chain fidelity == 1.0");
    assert_amp(fused, 0, ref->amplitudes[0], "fused 1q chain amp[0]");
    assert_amp(fused, 1, ref->amplitudes[1], "fused 1q chain amp[1]");
    qc2_destroy_register(ref);
    qc2_destroy_register(fused);

    /* 2. qc2_apply_fused_1q_sequence on entangled 4-qubit state + invalid input checks */
    Qc2Register *seq_ref = qc2_create_register(4);
    Qc2Register *seq_fused = qc2_create_register(4);
    qc2_hadamard(seq_ref, 0);
    qc2_cnot(seq_ref, 0, 2);
    qc2_cnot(seq_ref, 2, 3);
    qc2_hadamard(seq_fused, 0);
    qc2_cnot(seq_fused, 0, 2);
    qc2_cnot(seq_fused, 2, 3);

    qc2_hadamard(seq_ref, 2);
    qc2_t_gate(seq_ref, 2);
    qc2_rx(seq_ref, 2, angle);
    qc2_phase(seq_ref, 2);

    const Qc2Gate1Q chain[4] = {g_h, g_t, g_rx, g_s};
    assert_true(qc2_apply_fused_1q_sequence(seq_fused, 2, chain, 4) == 1,
                "qc2_apply_fused_1q_sequence(4q, target=2) succeeds");
    assert_true(QC2_ABS(qc2_fidelity(seq_ref, seq_fused) - QC2_1_0) < QC2_TEST_TOLERANCE,
                "qc2_apply_fused_1q_sequence 4q fidelity == 1.0");

    assert_true(qc2_apply_fused_1q_sequence(seq_fused, 0, NULL, 1) == 0, "fused_seq rejects NULL gates");
    assert_true(qc2_apply_fused_1q_sequence(seq_fused, 0, chain, 0) == 0, "fused_seq rejects count==0");
    assert_true(qc2_apply_fused_1q_sequence(seq_fused, 4, chain, 4) == 0, "fused_seq rejects invalid qubit");
    Qc2Gate1Q bad_gate = g_h;
    bad_gate.u00_re = (qc2_float)NAN;
    assert_true(qc2_apply_1q_matrix(seq_fused, 0, bad_gate) == 0, "qc2_apply_1q_matrix rejects NaN");
    qc2_destroy_register(seq_ref);
    qc2_destroy_register(seq_fused);

    /* 3. Cache-blocked qc2_walsh() and high-qubit apply_1q_gate on 14 qubits (dim=16384 > 4096) */
    Qc2Register *big = qc2_create_register(14);
    assert_true(qc2_walsh(big) == 1, "cache-blocked qc2_walsh(14q) succeeds");
    qc2_sync_host(big);
    qc2_float expected_unif = QC2_1_0 / (qc2_float)128.0;
    int all_ok = 1;
    for (size_t i = 0; i < big->dim; i++) {
        if (QC2_ABS(QC2_CREAL(big->amplitudes[i]) - expected_unif) > QC2_TEST_TOLERANCE ||
            QC2_ABS(QC2_CIMAG(big->amplitudes[i])) > QC2_TEST_TOLERANCE) {
            all_ok = 0;
            break;
        }
    }
    assert_true(all_ok, "qc2_walsh(14q) produces uniform 1/128 amplitudes");
    assert_true(qc2_walsh(big) == 1, "second qc2_walsh(14q) succeeds");
    assert_prob(big, 0, 0, QC2_1_0, "W^2 = I on Q0 (14q)");
    assert_prob(big, 13, 0, QC2_1_0, "W^2 = I on Q13 (14q high qubit)");
    assert_amp(big, 0, qc2_cfrom_real(QC2_1_0), "W^2|0> = |0> (14q amp[0])");
    qc2_destroy_register(big);

    /* 4. qc2_apply_controlled_1q_matrix() + invalid inputs */
    Qc2Register *cu_ref = qc2_create_register(2);
    Qc2Register *cu_mat = qc2_create_register(2);
    qc2_pauli_x(cu_ref, 0);
    qc2_ch(cu_ref, 0, 1);
    qc2_pauli_x(cu_mat, 0);
    assert_true(qc2_apply_controlled_1q_matrix(cu_mat, 0, 1, g_h) == 1,
                "qc2_apply_controlled_1q_matrix(H) succeeds");
    assert_true(QC2_ABS(qc2_fidelity(cu_ref, cu_mat) - QC2_1_0) < QC2_TEST_TOLERANCE,
                "qc2_apply_controlled_1q_matrix(H) matches CH");
    assert_true(qc2_apply_controlled_1q_matrix(cu_mat, 0, 0, g_h) == 0,
                "controlled_1q rejects control==target");
    assert_true(qc2_apply_controlled_1q_matrix(NULL, 0, 1, g_h) == 0,
                "controlled_1q rejects NULL reg");
    assert_true(qc2_apply_controlled_1q_matrix(cu_mat, 0, 2, g_h) == 0,
                "controlled_1q rejects out-of-range target");
    assert_true(qc2_apply_controlled_1q_matrix(cu_mat, 0, 1, bad_gate) == 0,
                "controlled_1q rejects NaN");
    qc2_destroy_register(cu_ref);
    qc2_destroy_register(cu_mat);

    /* 5. Controlled-gate cache blocking (all 4 regimes on 14 qubits, dim=16384) */
    Qc2Register *cb = qc2_create_register(14);
    /* Regime 1: control < 12, target < 12 (1 -> 5) */
    qc2_pauli_x(cb, 1);
    assert_true(qc2_cnot(cb, 1, 5) == 1, "controlled blocking (low,low) succeeds");
    assert_prob(cb, 5, 1, QC2_1_0, "controlled blocking (1,5) flips Q5");
    /* Regime 2: control >= 12, target < 12 (13 -> 2) */
    qc2_reset(cb);
    qc2_pauli_x(cb, 13);
    assert_true(qc2_cnot(cb, 13, 2) == 1, "controlled blocking (high,low) succeeds");
    assert_prob(cb, 2, 1, QC2_1_0, "controlled blocking (13,2) flips Q2");
    /* Regime 3: control < 12, target >= 12 (2 -> 13) */
    qc2_reset(cb);
    qc2_pauli_x(cb, 2);
    assert_true(qc2_cnot(cb, 2, 13) == 1, "controlled blocking (low,high) succeeds");
    assert_prob(cb, 13, 1, QC2_1_0, "controlled blocking (2,13) flips Q13");
    /* Regime 4: control >= 12, target >= 12 (12 -> 13) with controlled-H */
    qc2_reset(cb);
    qc2_pauli_x(cb, 12);
    assert_true(qc2_apply_controlled_1q_matrix(cb, 12, 13, g_h) == 1,
                "controlled blocking (high,high) CH succeeds");
    assert_prob(cb, 13, 1, QC2_0_5, "controlled blocking (12,13) CH P(Q13=1)=0.5");
    qc2_sync_host(cb);
    size_t idx_c1_t0 = (size_t)1 << 12;
    size_t idx_c1_t1 = ((size_t)1 << 12) | ((size_t)1 << 13);
    assert_amp(cb, idx_c1_t0, qc2_cfrom_real(inv_s2), "controlled blocking (12,13) amp |10>");
    assert_amp(cb, idx_c1_t1, qc2_cfrom_real(inv_s2), "controlled blocking (12,13) amp |11>");
    /* Dirty post-gate qc2_normalize() check (exercises OpenCL GPU scale path) */
    assert_true(qc2_normalize(cb) == 1, "qc2_normalize on dirty post-gate 14q succeeds");
    assert_prob(cb, 12, 1, QC2_1_0, "post-normalize Q12 stays |1>");
    qc2_destroy_register(cb);

    /* 6. OpenMP partial_trace on 13 qubits (dim=8192 >= 4096) */
    Qc2Register *pt_reg = qc2_create_register(13);
    qc2_hadamard(pt_reg, 0);
    qc2_cnot(pt_reg, 0, 12);
    int traced_11[11];
    for (int i = 0; i < 11; i++) traced_11[i] = i + 1;
    const int rem_2[2] = {0, 12};
    qc2_float *pt_probs = qc2_partial_trace(pt_reg, traced_11, 11, rem_2, 2);
    assert_true(pt_probs != NULL, "OpenMP partial_trace(13q -> 2q) succeeds");
    if (pt_probs) {
        assert_true(QC2_ABS(pt_probs[0] - QC2_0_5) < QC2_TEST_TOLERANCE, "13q PT |00> == 0.5");
        assert_true(QC2_ABS(pt_probs[1]) < QC2_TEST_TOLERANCE, "13q PT |01> == 0.0");
        assert_true(QC2_ABS(pt_probs[2]) < QC2_TEST_TOLERANCE, "13q PT |10> == 0.0");
        assert_true(QC2_ABS(pt_probs[3] - QC2_0_5) < QC2_TEST_TOLERANCE, "13q PT |11> == 0.5");
        free(pt_probs);
    }
    qc2_destroy_register(pt_reg);
}

int main(void) {
    double start_time = get_time_sec();

    if (!qc2_init()) {
        fprintf(stderr, "Failed to initialize QC library.\n");
        return 1;
    }
    printf("Running QC Test Suite...\n");
    printf("--------------------------\n");

    test_single_qubit_gates();
    test_rotations();
    test_multi_qubit_gates();

    test_new_single_qubit_gates();
    test_controlled_gates_new();
    test_two_qubit_rotation_gates();
    test_three_qubit_gates_new();
    test_utilities_new();
    test_lifecycle_and_aliases();
    test_edge_cases_and_safety();
    test_measurement_statistics();
    test_gate_fusion_and_cache_blocking();

    printf("\n--------------------------\n");
    printf("Tests Passed: %d\n", tests_passed);
    printf("Tests Failed: %d\n", tests_failed);

    qc2_destroy();

    double end_time = get_time_sec();
    print_test_metrics(start_time, end_time);

    return (tests_failed == 0) ? 0 : 1;
}
