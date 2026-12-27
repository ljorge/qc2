#include "../qc2.h"
#include <limits.h>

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

static void assert_prob(const QuantumRegister *reg, int qubit, int target_val, qfloat expected_prob, const char *test_name) {
    qfloat prob = (target_val == 1) ? get_prob_one(reg, qubit) : get_prob_zero(reg, qubit);
    if (Q_ABS(prob - expected_prob) < Q_TEST_TOLERANCE) {
        printf("[PASS] %s: Prob(Q%d=%d) = %.2" Q_FMT "\n", test_name, qubit, target_val, prob);
        tests_passed++;
    } else {
        printf("[FAIL] %s: Prob(Q%d=%d) = %.2" Q_FMT " (Expected: %.2" Q_FMT ")\n", test_name, qubit, target_val, prob, expected_prob);
        tests_failed++;
    }
}

static void assert_amp(const QuantumRegister *reg, size_t idx, cfloat expected, const char *test_name) {
    if (!reg || idx >= reg->dim) {
        printf("[FAIL] %s: invalid register/index\n", test_name);
        tests_failed++;
        return;
    }
    // Force OpenCL host synchronization when GPU backend is active
    (void)get_prob_one(reg, 0);
    cfloat actual = reg->amplitudes[idx];
    qfloat dre = Q_ABS(Q_CREAL(actual) - Q_CREAL(expected));
    qfloat dim = Q_ABS(Q_CIMAG(actual) - Q_CIMAG(expected));
    if (dre < Q_TEST_TOLERANCE && dim < Q_TEST_TOLERANCE) {
        printf("[PASS] %s: Amp[%zu] = %.3" Q_FMT " + %.3" Q_FMT "i\n",
               test_name, idx, Q_CREAL(actual), Q_CIMAG(actual));
        tests_passed++;
    } else {
        printf("[FAIL] %s: Amp[%zu] = %.3" Q_FMT " + %.3" Q_FMT "i (Expected: %.3" Q_FMT " + %.3" Q_FMT "i)\n",
               test_name, idx, Q_CREAL(actual), Q_CIMAG(actual), Q_CREAL(expected), Q_CIMAG(expected));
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
    const qfloat inv_s2 = Q_1_0 / Q_SQRT(Q_2_0);

    // Pauli X
    QuantumRegister *r = create_register(1);
    q_pauli_x(r, 0);
    assert_prob(r, 0, 1, Q_1_0, "Pauli-X (|0> -> |1>)");
    assert_amp(r, 1, Q_1_0, "Pauli-X amp");
    destroy_register(r);

    // Pauli Y (|0> -> i|1>)
    r = create_register(1);
    q_pauli_y(r, 0);
    assert_prob(r, 0, 1, Q_1_0, "Pauli-Y (|0> -> |1>)");
    assert_amp(r, 1, Q_I, "Pauli-Y amp");
    destroy_register(r);

    // Pauli Z (|1> -> -|1>)
    r = create_register(1);
    q_pauli_x(r, 0); // |1>
    q_pauli_z(r, 0); // -|1>
    assert_prob(r, 0, 1, Q_1_0, "Pauli-Z (|1> -> -|1>) [Check Prob]");
    assert_amp(r, 1, -Q_1_0, "Pauli-Z amp");
    destroy_register(r);

    // Hadamard: H|0> = |+> and H|1> = |->
    r = create_register(1);
    q_hadamard(r, 0);
    assert_prob(r, 0, 1, Q_0_5, "Hadamard (|0> -> |+>)");
    assert_amp(r, 0, inv_s2, "Hadamard |+> amp[0]");
    assert_amp(r, 1, inv_s2, "Hadamard |+> amp[1]");
    qc2_reset(r);
    q_pauli_x(r, 0);
    q_hadamard(r, 0);
    assert_amp(r, 0, inv_s2, "Hadamard |-> amp[0]");
    assert_amp(r, 1, -inv_s2, "Hadamard |-> amp[1]");
    destroy_register(r);

    // Phase (S) Gate: S(|+>) = (|0> + i|1>)/sqrt(2)
    r = create_register(1);
    q_hadamard(r, 0);
    q_phase(r, 0);
    assert_prob(r, 0, 1, Q_0_5, "Phase (S) on |+>");
    assert_amp(r, 1, Q_I * inv_s2, "Phase (S) amp[1] on |+>");
    destroy_register(r);

    // T Gate: T|1> = e^(i*pi/4)|1>, T^2 = S, T^4 = Z
    r = create_register(1);
    q_pauli_x(r, 0); // |1>
    q_t_gate(r, 0);
    assert_prob(r, 0, 1, Q_1_0, "T Gate on |1> (Check Prob)");
    assert_amp(r, 1, Q_CEXP(Q_I * Q_PI_QUARTER), "T Gate amp[1] on |1>");
    q_t_gate(r, 0);
    assert_amp(r, 1, Q_I, "T^2 = S amp[1] on |1>");
    qc2_reset(r);
    q_hadamard(r, 0);
    for (int i = 0; i < 4; i++) q_t_gate(r, 0);
    q_hadamard(r, 0);
    assert_prob(r, 0, 1, Q_1_0, "T^4 = Z (via H-T^4-H = X)");
    destroy_register(r);
}

static void test_rotations(void) {
    printf("\n--- Rotation Gates ---\n");
    const qfloat inv_s2 = Q_1_0 / Q_SQRT(Q_2_0);

    // RX(PI)|0> = -i|1>
    QuantumRegister *r = create_register(1);
    q_rx(r, 0, Q_PI);
    assert_prob(r, 0, 1, Q_1_0, "RX(PI) similar to X");
    assert_amp(r, 1, -Q_I, "RX(PI) amp[1] = -i");
    destroy_register(r);

    // RY(PI/2)|0> = (|0> + |1>)/sqrt(2)
    r = create_register(1);
    q_ry(r, 0, Q_PI_HALF);
    assert_prob(r, 0, 1, Q_0_5, "RY(PI/2) superposition");
    assert_amp(r, 0, inv_s2, "RY(PI/2) amp[0] = 1/sqrt(2)");
    assert_amp(r, 1, inv_s2, "RY(PI/2) amp[1] = 1/sqrt(2)");
    destroy_register(r);

    // RZ(PI) on |+> -> (-i|0> + i|1>)/sqrt(2) -> H -> |1>
    r = create_register(1);
    q_hadamard(r, 0);
    q_rz(r, 0, Q_PI);
    assert_amp(r, 0, -Q_I * inv_s2, "RZ(PI) on |+> amp[0] = -i/sqrt(2)");
    assert_amp(r, 1, Q_I * inv_s2, "RZ(PI) on |+> amp[1] = i/sqrt(2)");
    q_hadamard(r, 0);
    assert_prob(r, 0, 1, Q_1_0, "RZ(PI) equivalent to Z (verified via H-Z-H = X)");
    destroy_register(r);

    int steps = 360 / QC2_U3_TEST_STEP_DEG;
    int step_deg = QC2_U3_TEST_STEP_DEG;

    printf("\n[INFO] U3 Sweep (|0> input): Steps of %d degrees (%d steps per loop -> %d total tests)\n",
            step_deg, steps, steps * steps * steps);

    int step_count = 0;
    r = create_register(1);

    for (int t = 0; t < steps; t++) {
        for (int p = 0; p < steps; p++) {
            for (int l = 0; l < steps; l++) {
                qfloat theta = (qfloat)(t * step_deg) * (Q_PI / Q_180_0);
                qfloat phi = (qfloat)(p * step_deg) * (Q_PI / Q_180_0);
                qfloat lambda = (qfloat)(l * step_deg) * (Q_PI / Q_180_0);

                qc2_reset(r);
                q_u3(r, 0, theta, phi, lambda);
                (void)get_prob_one(r, 0); // Sync OpenCL if active

                qfloat half_t = theta / Q_2_0;
                cfloat exp_a0 = Q_COS(half_t);
                cfloat exp_a1 = (Q_COS(phi) + Q_I * Q_SIN(phi)) * Q_SIN(half_t);

                qfloat err0_re = Q_ABS(Q_CREAL(r->amplitudes[0]) - Q_CREAL(exp_a0));
                qfloat err0_im = Q_ABS(Q_CIMAG(r->amplitudes[0]) - Q_CIMAG(exp_a0));
                qfloat err1_re = Q_ABS(Q_CREAL(r->amplitudes[1]) - Q_CREAL(exp_a1));
                qfloat err1_im = Q_ABS(Q_CIMAG(r->amplitudes[1]) - Q_CIMAG(exp_a1));

                if (err0_re > Q_TEST_TOLERANCE || err0_im > Q_TEST_TOLERANCE ||
                    err1_re > Q_TEST_TOLERANCE || err1_im > Q_TEST_TOLERANCE) {
                    printf("[FAIL] U3|0>(%.2" Q_FMT ", %.2" Q_FMT ", %.2" Q_FMT ")\n", theta, phi, lambda);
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
                qfloat theta = (qfloat)(t * step1_deg) * (Q_PI / Q_180_0);
                qfloat phi = (qfloat)(p * step1_deg) * (Q_PI / Q_180_0);
                qfloat lambda = (qfloat)(l * step1_deg) * (Q_PI / Q_180_0);

                qc2_reset(r);
                q_pauli_x(r, 0);
                q_u3(r, 0, theta, phi, lambda);
                (void)get_prob_one(r, 0); // Sync OpenCL if active

                qfloat half_t = theta / Q_2_0;
                cfloat exp_a0 = -(Q_COS(lambda) + Q_I * Q_SIN(lambda)) * Q_SIN(half_t);
                cfloat exp_a1 = (Q_COS(phi + lambda) + Q_I * Q_SIN(phi + lambda)) * Q_COS(half_t);

                qfloat err0_re = Q_ABS(Q_CREAL(r->amplitudes[0]) - Q_CREAL(exp_a0));
                qfloat err0_im = Q_ABS(Q_CIMAG(r->amplitudes[0]) - Q_CIMAG(exp_a0));
                qfloat err1_re = Q_ABS(Q_CREAL(r->amplitudes[1]) - Q_CREAL(exp_a1));
                qfloat err1_im = Q_ABS(Q_CIMAG(r->amplitudes[1]) - Q_CIMAG(exp_a1));

                if (err0_re > Q_TEST_TOLERANCE || err0_im > Q_TEST_TOLERANCE ||
                    err1_re > Q_TEST_TOLERANCE || err1_im > Q_TEST_TOLERANCE) {
                    printf("[FAIL] U3|1>(%.2" Q_FMT ", %.2" Q_FMT ", %.2" Q_FMT ")\n", theta, phi, lambda);
                    tests_failed++;
                } else {
                    step1_count++;
                }
            }
        }
    }
    destroy_register(r);
    tests_passed += step1_count;
    printf("[INFO] U3 |1> Parametric Sweep: %d combinations verified (amp[0] & amp[1]).\n", step1_count);
}

static void test_multi_qubit_gates(void) {
    printf("\n--- Multi Qubit Gates ---\n");

    // CNOT: control=1 and control=0
    QuantumRegister *r = create_register(2);
    q_pauli_x(r, 0); // Control = 1
    q_cnot(r, 0, 1); // Target flips to 1
    assert_prob(r, 1, 1, Q_1_0, "CNOT (10 -> 11)");
    qc2_reset(r);
    q_cnot(r, 0, 1); // Control = 0
    assert_prob(r, 1, 0, Q_1_0, "CNOT control=0 leaves target unchanged");
    destroy_register(r);

    // CZ Gate: control=1 and control=0
    r = create_register(2);
    q_pauli_x(r, 0); // Control = 1
    q_hadamard(r, 1); // Target = +
    q_cz(r, 0, 1);
    q_hadamard(r, 1); // Should become 1
    assert_prob(r, 1, 1, Q_1_0, "CZ (1+ -> 1-) checked via H");
    qc2_reset(r);
    q_hadamard(r, 1); // Control = 0, Target = +
    q_cz(r, 0, 1);
    q_hadamard(r, 1); // Should stay 0
    assert_prob(r, 1, 0, Q_1_0, "CZ control=0 leaves target unchanged");
    destroy_register(r);

    // SWAP
    r = create_register(2);
    q_pauli_x(r, 0); // Q0=1, Q1=0
    q_swap(r, 0, 1);
    assert_prob(r, 0, 0, Q_1_0, "SWAP Q0 (1->0)");
    assert_prob(r, 1, 1, Q_1_0, "SWAP Q1 (0->1)");
    destroy_register(r);

    // Controlled-Y: control=1 (amp[3] = i) and control=0
    r = create_register(2);
    q_pauli_x(r, 0); // Control = 1
    q_cy(r, 0, 1);
    assert_prob(r, 1, 1, Q_1_0, "CY (10 -> 11) [i|1>]");
    assert_amp(r, 3, Q_I, "CY amp[3] = i");
    qc2_reset(r);
    q_cy(r, 0, 1); // Control = 0
    assert_prob(r, 1, 0, Q_1_0, "CY control=0 leaves target unchanged");
    destroy_register(r);

    // CCNOT (Toffoli): both controls=1 and one control=0
    r = create_register(3);
    q_pauli_x(r, 0);
    q_pauli_x(r, 1);
    q_ccnot(r, 0, 1, 2); // 110 -> 111
    assert_prob(r, 2, 1, Q_1_0, "Toffoli (110 -> 111)");
    qc2_reset(r);
    q_pauli_x(r, 0); // only control1 = 1
    q_ccnot(r, 0, 1, 2);
    assert_prob(r, 2, 0, Q_1_0, "Toffoli (100 -> 100) unchanged");
    destroy_register(r);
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
    printf("sizeof(qfloat): %zu\n", sizeof(qfloat));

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
    const qfloat inv_s2 = Q_1_0 / Q_SQRT(Q_2_0);

    // Identity gate
    QuantumRegister *r = create_register(1);
    q_identity(r, 0);
    assert_prob(r, 0, 0, Q_1_0, "Identity on |0>");
    q_pauli_x(r, 0);
    q_identity(r, 0);
    assert_prob(r, 0, 1, Q_1_0, "Identity on |1>");
    destroy_register(r);

    // sqrt(X) - Square root of NOT
    r = create_register(1);
    q_sqrt_x(r, 0);
    q_sqrt_x(r, 0);
    assert_prob(r, 0, 1, Q_1_0, "sqrt(X)^2 = X");
    destroy_register(r);

    // sqrt(Z) - Square root of Z (equivalent to S gate)
    r = create_register(1);
    q_hadamard(r, 0);
    q_sqrt_z(r, 0);
    assert_amp(r, 1, Q_I * inv_s2, "sqrt(Z) phase on |+>");
    q_sqrt_z(r, 0);
    q_hadamard(r, 0);
    assert_prob(r, 0, 1, Q_1_0, "sqrt(Z)^2 = Z (via H-Z-H = X)");
    destroy_register(r);

    // U1 gate (phase)
    r = create_register(1);
    q_hadamard(r, 0);
    q_u1(r, 0, Q_PI);
    assert_amp(r, 1, -inv_s2, "U1(PI) on |+> amp[1] = -1/sqrt(2)");
    q_hadamard(r, 0);
    assert_prob(r, 0, 1, Q_1_0, "U1(PI) = Z (via H-Z-H = X)");
    qc2_reset(r);
    q_hadamard(r, 0);
    q_u1(r, 0, Q_PI_HALF);
    assert_amp(r, 1, Q_I * inv_s2, "U1(PI/2) on |+> amp[1] = i/sqrt(2)");
    destroy_register(r);

    // P and P dagger gates
    r = create_register(1);
    q_hadamard(r, 0);
    q_phase(r, 0);
    assert_prob(r, 0, 1, Q_0_5, "P on |+>");
    assert_amp(r, 1, Q_I * inv_s2, "P amp[1] on |+>");
    q_p_dagger(r, 0);
    q_hadamard(r, 0);
    assert_prob(r, 0, 0, Q_1_0, "P * P_dagger = I");
    destroy_register(r);

    // q_p wrapper
    r = create_register(1);
    q_hadamard(r, 0);
    q_p(r, 0);
    assert_amp(r, 1, Q_I * inv_s2, "q_p wrapper phase on |+>");
    destroy_register(r);

    // q_p_dagger phase
    r = create_register(1);
    q_hadamard(r, 0);
    q_p_dagger(r, 0);
    assert_prob(r, 0, 1, Q_0_5, "P_dagger on |+>");
    assert_amp(r, 1, -Q_I * inv_s2, "P_dagger amp[1] on |+>");
    destroy_register(r);

    // U2(pi/2, pi) on |0> and |1>
    r = create_register(1);
    q_u2(r, 0, Q_PI_HALF, Q_PI);
    assert_amp(r, 0, inv_s2, "U2(pi/2, pi)|0> amp[0]");
    assert_amp(r, 1, Q_I * inv_s2, "U2(pi/2, pi)|0> amp[1]");
    qc2_reset(r);
    q_pauli_x(r, 0);
    q_u2(r, 0, Q_PI_HALF, Q_PI);
    assert_amp(r, 0, inv_s2, "U2(pi/2, pi)|1> amp[0]");
    assert_amp(r, 1, -Q_I * inv_s2, "U2(pi/2, pi)|1> amp[1]");
    destroy_register(r);

    // Walsh-Hadamard - verify uniform superposition |++>
    r = create_register(2);
    q_walsh(r);
    assert_prob(r, 0, 1, Q_0_5, "Walsh(2) - Q0 prob");
    assert_prob(r, 1, 1, Q_0_5, "Walsh(2) - Q1 prob");
    destroy_register(r);
}

static void test_controlled_gates_new(void) {
    printf("\n--- New Controlled Gates ---\n");
    const qfloat inv_s2 = Q_1_0 / Q_SQRT(Q_2_0);

    // CP - Controlled Phase
    QuantumRegister *r = create_register(2);
    q_pauli_x(r, 0); // Control = 1
    q_hadamard(r, 1); // Target = |+>
    q_cp(r, 0, 1, Q_PI_HALF);
    assert_amp(r, 1, inv_s2, "CP(PI/2) on |1+> amp[1]");
    assert_amp(r, 3, Q_I * inv_s2, "CP(PI/2) on |1+> amp[3]");
    qc2_reset(r);
    q_hadamard(r, 1); // Control = 0, Target = |+>
    q_cp(r, 0, 1, Q_PI);
    q_hadamard(r, 1);
    assert_prob(r, 1, 0, Q_1_0, "CP control=0 leaves target unchanged");
    destroy_register(r);

    // CH - Controlled Hadamard
    r = create_register(2);
    q_pauli_x(r, 0);
    q_ch(r, 0, 1);
    assert_prob(r, 1, 1, Q_0_5, "CH on |10>");
    qc2_reset(r);
    q_ch(r, 0, 1); // Control = 0
    assert_prob(r, 1, 0, Q_1_0, "CH control=0 leaves target unchanged");
    destroy_register(r);

    // CS - Controlled Phase S (amp[3]=i/sqrt(2), CS^2=CZ, CS^4=I)
    r = create_register(2);
    q_pauli_x(r, 0);
    q_hadamard(r, 1);
    q_cs(r, 0, 1);
    assert_amp(r, 3, Q_I * inv_s2, "CS on |1+> amp[3] = i/sqrt(2)");
    q_cs(r, 0, 1);
    q_hadamard(r, 1);
    assert_prob(r, 1, 1, Q_1_0, "CS^2 = CZ");
    qc2_reset(r);
    q_pauli_x(r, 0);
    q_hadamard(r, 1);
    for (int i = 0; i < 4; i++) q_cs(r, 0, 1);
    q_hadamard(r, 1);
    assert_prob(r, 1, 0, Q_1_0, "CS^4 = I");
    qc2_reset(r);
    q_hadamard(r, 1);
    q_cs(r, 0, 1);
    q_hadamard(r, 1);
    assert_prob(r, 1, 0, Q_1_0, "CS control=0 leaves target unchanged");
    destroy_register(r);

    // CT - Controlled T (CT^4 = CZ, CT^8 = I, control=0 unchanged)
    r = create_register(2);
    q_pauli_x(r, 0);
    q_hadamard(r, 1);
    for (int i = 0; i < 4; i++) q_ct(r, 0, 1);
    q_hadamard(r, 1);
    assert_prob(r, 1, 1, Q_1_0, "CT^4 = CZ");
    qc2_reset(r);
    q_pauli_x(r, 0);
    q_hadamard(r, 1);
    for (int i = 0; i < 8; i++) q_ct(r, 0, 1);
    q_hadamard(r, 1);
    assert_prob(r, 1, 0, Q_1_0, "CT^8 = I");
    qc2_reset(r);
    q_hadamard(r, 1);
    q_ct(r, 0, 1);
    q_hadamard(r, 1);
    assert_prob(r, 1, 0, Q_1_0, "CT control=0 leaves target unchanged");
    destroy_register(r);

    // CRX, CRY, CRZ (control=1 and control=0)
    r = create_register(2);
    q_pauli_x(r, 0);
    q_crx(r, 0, 1, Q_PI);
    assert_prob(r, 1, 1, Q_1_0, "CRX(PI)");
    qc2_reset(r);
    q_crx(r, 0, 1, Q_PI);
    assert_prob(r, 1, 0, Q_1_0, "CRX control=0 leaves target unchanged");
    destroy_register(r);

    r = create_register(2);
    q_pauli_x(r, 0);
    q_cry(r, 0, 1, Q_PI);
    assert_prob(r, 1, 1, Q_1_0, "CRY(PI)");
    qc2_reset(r);
    q_cry(r, 0, 1, Q_PI);
    assert_prob(r, 1, 0, Q_1_0, "CRY control=0 leaves target unchanged");
    destroy_register(r);

    r = create_register(2);
    q_pauli_x(r, 0);
    q_hadamard(r, 1);
    q_crz(r, 0, 1, Q_PI);
    q_hadamard(r, 1);
    assert_prob(r, 1, 1, Q_1_0, "CRZ(PI)");
    qc2_reset(r);
    q_hadamard(r, 1);
    q_crz(r, 0, 1, Q_PI);
    q_hadamard(r, 1);
    assert_prob(r, 1, 0, Q_1_0, "CRZ control=0 leaves target unchanged");
    destroy_register(r);

    // CU1 (control=1 and control=0)
    r = create_register(2);
    q_pauli_x(r, 0);
    q_hadamard(r, 1);
    q_cu1(r, 0, 1, Q_PI);
    q_hadamard(r, 1);
    assert_prob(r, 1, 1, Q_1_0, "CU1(PI) acts as CZ");
    qc2_reset(r);
    q_hadamard(r, 1);
    q_cu1(r, 0, 1, Q_PI);
    q_hadamard(r, 1);
    assert_prob(r, 1, 0, Q_1_0, "CU1 control=0 leaves target unchanged");
    destroy_register(r);

    // CZ_EQUIV
    r = create_register(2);
    q_pauli_x(r, 0);
    q_hadamard(r, 1);
    q_cz_equiv(r, 0, 1);
    q_hadamard(r, 1);
    assert_prob(r, 1, 1, Q_1_0, "CZ_EQUIV acts as CZ");
    destroy_register(r);
}

static void test_two_qubit_rotation_gates(void) {
    printf("\n--- Two-Qubit Rotation Gates ---\n");
    const qfloat inv_s2 = Q_1_0 / Q_SQRT(Q_2_0);

    // iSWAP: Q0=1, Q1=0 (index 1) -> i * |Q1=1, Q0=0> (index 2)
    QuantumRegister *r = create_register(2);
    q_pauli_x(r, 0);
    q_iswap(r, 0, 1);
    assert_prob(r, 0, 0, Q_1_0, "iSWAP Q0 (1->0)");
    assert_prob(r, 1, 1, Q_1_0, "iSWAP Q1 (0->1)");
    assert_amp(r, 2, Q_I, "iSWAP amp[2] = i");
    destroy_register(r);

    // sqrt(CNOT): control=1 and control=0
    r = create_register(2);
    q_pauli_x(r, 0);
    q_sqrt_cnot(r, 0, 1);
    q_sqrt_cnot(r, 0, 1);
    assert_prob(r, 1, 1, Q_1_0, "sqrt(CNOT)^2 = CNOT");
    qc2_reset(r);
    q_sqrt_cnot(r, 0, 1);
    assert_prob(r, 1, 0, Q_1_0, "sqrt(CNOT) control=0 leaves target unchanged");
    destroy_register(r);

    // RXX(PI)|00> = -i|11>, RXX(PI/2)|00> = (|00> - i|11>)/sqrt(2)
    r = create_register(2);
    q_rxx(r, 0, 1, Q_PI);
    assert_prob(r, 0, 1, Q_1_0, "RXX(PI) on |00> Q0=1");
    assert_prob(r, 1, 1, Q_1_0, "RXX(PI) on |00> Q1=1");
    assert_amp(r, 3, -Q_I, "RXX(PI) on |00> amp[3] = -i");
    qc2_reset(r);
    q_rxx(r, 0, 1, Q_PI_HALF);
    assert_amp(r, 0, inv_s2, "RXX(PI/2) on |00> amp[0]");
    assert_amp(r, 3, -Q_I * inv_s2, "RXX(PI/2) on |00> amp[3]");
    destroy_register(r);

    // RYY(PI)|00> = i|11>, RYY(PI/2)|00> = (|00> + i|11>)/sqrt(2)
    r = create_register(2);
    q_ryy(r, 0, 1, Q_PI);
    assert_prob(r, 0, 1, Q_1_0, "RYY(PI) on |00> Q0=1");
    assert_prob(r, 1, 1, Q_1_0, "RYY(PI) on |00> Q1=1");
    assert_amp(r, 3, Q_I, "RYY(PI) on |00> amp[3] = i");
    qc2_reset(r);
    q_ryy(r, 0, 1, Q_PI_HALF);
    assert_amp(r, 0, inv_s2, "RYY(PI/2) on |00> amp[0]");
    assert_amp(r, 3, Q_I * inv_s2, "RYY(PI/2) on |00> amp[3]");
    destroy_register(r);

    // RZZ(PI/2)|++> verifies relative phases across all 4 amplitudes
    r = create_register(2);
    q_hadamard(r, 0);
    q_hadamard(r, 1);
    q_rzz(r, 0, 1, Q_PI_HALF);
    cfloat em = Q_CEXP(-Q_I * Q_PI_QUARTER) * Q_0_5;
    cfloat ep = Q_CEXP(Q_I * Q_PI_QUARTER) * Q_0_5;
    assert_amp(r, 0, em, "RZZ(PI/2) on |++> amp[0]");
    assert_amp(r, 1, ep, "RZZ(PI/2) on |++> amp[1]");
    assert_amp(r, 2, ep, "RZZ(PI/2) on |++> amp[2]");
    assert_amp(r, 3, em, "RZZ(PI/2) on |++> amp[3]");
    destroy_register(r);

    // ECR - unified |qubit1, qubit2> ordering
    r = create_register(2);
    q_pauli_x(r, 1); // Start at |qubit1=1, qubit2=0>
    q_ecr(r, 1, 0);
    assert_prob(r, 1, 0, Q_1_0, "ECR(1,0) on |10> flips Q1 completely to 0");
    assert_prob(r, 0, 1, Q_0_5, "ECR(1,0) on |10> superposes Q0");
    destroy_register(r);

    r = create_register(2);
    q_pauli_x(r, 1); // Start at |qubit1=0, qubit2=1>
    q_ecr(r, 0, 1);
    assert_prob(r, 0, 1, Q_1_0, "ECR(0,1) on |01> flips Q0 completely to 1");
    assert_prob(r, 1, 1, Q_0_5, "ECR(0,1) on |01> superposes Q1");
    assert_amp(r, 1, -Q_I * inv_s2, "ECR(0,1) on |01> amp[1]");
    assert_amp(r, 3, inv_s2, "ECR(0,1) on |01> amp[3]");
    destroy_register(r);

    r = create_register(2);
    q_pauli_x(r, 0); // Start at |qubit1=0, qubit2=1>
    q_ecr(r, 1, 0);
    assert_prob(r, 1, 1, Q_1_0, "ECR(1,0) on |01> flips Q1 completely to 1");
    assert_prob(r, 0, 1, Q_0_5, "ECR(1,0) on |01> superposes Q0");
    destroy_register(r);
}

static void test_three_qubit_gates_new(void) {
    printf("\n--- New Three-Qubit Gates ---\n");
    const qfloat inv_s2 = Q_1_0 / Q_SQRT(Q_2_0);

    // Fredkin (CSWAP) - control=0 (no change)
    QuantumRegister *r = create_register(3);
    q_pauli_x(r, 2);
    q_fredkin(r, 0, 1, 2);
    assert_prob(r, 2, 1, Q_1_0, "Fredkin control=0");
    destroy_register(r);

    // Fredkin (CSWAP) - control=1 (swaps 01 to 10)
    r = create_register(3);
    q_pauli_x(r, 0);
    q_pauli_x(r, 2);
    q_fredkin(r, 0, 1, 2);
    assert_prob(r, 1, 1, Q_1_0, "Fredkin control=1 swaps |01> to |10>");
    assert_prob(r, 2, 0, Q_1_0, "Fredkin control=1 swaps |01> to |10>");
    destroy_register(r);

    // Fredkin (CSWAP) - unsorted qubits (control=1, target1=2, target2=0)
    r = create_register(3);
    q_pauli_x(r, 1);
    q_pauli_x(r, 2);
    q_fredkin(r, 1, 2, 0);
    assert_prob(r, 0, 1, Q_1_0, "Fredkin(1,2,0) swaps Q2 to Q0 (Q0=1)");
    assert_prob(r, 2, 0, Q_1_0, "Fredkin(1,2,0) swaps Q2 to Q0 (Q2=0)");
    destroy_register(r);

    // CCZ - phase flip on |11+> and control=0 unchanged
    r = create_register(3);
    q_pauli_x(r, 0);
    q_pauli_x(r, 1);
    q_hadamard(r, 2);
    q_ccz(r, 0, 1, 2);
    q_hadamard(r, 2);
    assert_prob(r, 2, 1, Q_1_0, "CCZ flips phase on |11+>");
    qc2_reset(r);
    q_pauli_x(r, 0);
    q_hadamard(r, 2);
    q_ccz(r, 0, 1, 2);
    q_hadamard(r, 2);
    assert_prob(r, 2, 0, Q_1_0, "CCZ control=0 leaves target unchanged");
    destroy_register(r);

    // CCZ^2 = I
    r = create_register(3);
    q_pauli_x(r, 0);
    q_pauli_x(r, 1);
    q_pauli_x(r, 2);
    q_ccz(r, 0, 1, 2);
    q_ccz(r, 0, 1, 2);
    assert_prob(r, 2, 1, Q_1_0, "CCZ^2 = I");
    destroy_register(r);

    // CCP(PI) = CCZ and control=0 unchanged
    r = create_register(3);
    q_pauli_x(r, 0);
    q_pauli_x(r, 1);
    q_hadamard(r, 2);
    q_ccp(r, 0, 1, 2, Q_PI);
    q_hadamard(r, 2);
    assert_prob(r, 2, 1, Q_1_0, "CCP(PI) acts as CCZ");
    qc2_reset(r);
    q_pauli_x(r, 0);
    q_hadamard(r, 2);
    q_ccp(r, 0, 1, 2, Q_PI);
    q_hadamard(r, 2);
    assert_prob(r, 2, 0, Q_1_0, "CCP control=0 leaves target unchanged");
    destroy_register(r);

    // Toffoli wrapper
    r = create_register(3);
    q_pauli_x(r, 0);
    q_pauli_x(r, 1);
    q_toffoli(r, 0, 1, 2);
    assert_prob(r, 2, 1, Q_1_0, "Toffoli wrapper");
    destroy_register(r);

    // CCH - verify amplitudes on |110> (indices 3 and 7) and control=0 unchanged
    r = create_register(3);
    q_pauli_x(r, 0);
    q_pauli_x(r, 1);
    q_cch(r, 0, 1, 2);
    assert_amp(r, 3, inv_s2, "CCH on |110> amp[3]");
    assert_amp(r, 7, inv_s2, "CCH on |110> amp[7]");
    q_hadamard(r, 2);
    assert_prob(r, 2, 0, Q_1_0, "CCH on |110> maps 0 to + and then H maps to 0");
    qc2_reset(r);
    q_pauli_x(r, 0);
    q_cch(r, 0, 1, 2);
    assert_prob(r, 2, 0, Q_1_0, "CCH control=0 leaves target unchanged");
    destroy_register(r);
}

static void test_utilities_new(void) {
    printf("\n--- Utility Functions ---\n");
    const qfloat inv_s2 = Q_1_0 / Q_SQRT(Q_2_0);

    // q_normalize
    QuantumRegister *r = create_register(1);
    r->amplitudes[0] = Q_2_0;
    assert_true(q_normalize(r) == 1, "Normalize returns 1 for norm 2");
    assert_prob(r, 0, 0, Q_1_0, "Normalize");
    destroy_register(r);

    // q_normalize near-unit drift
    r = create_register(1);
    r->amplitudes[0] = (qfloat)0.995;
    assert_true(q_normalize(r) == 1, "Normalize near-unit drift succeeds");
    assert_amp(r, 0, Q_1_0, "Normalize near-unit drift sets amp=1");
    destroy_register(r);

    // q_normalize small norm
    r = create_register(1);
    r->amplitudes[0] = (qfloat)0.05;
    assert_true(q_normalize(r) == 1, "Normalize small norm succeeds");
    assert_amp(r, 0, Q_1_0, "Normalize small norm sets amp=1");
    destroy_register(r);

    // q_normalize zero vector
    r = create_register(1);
    r->amplitudes[0] = Q_0_0;
    assert_true(q_normalize(r) == 0, "Normalize zero vector returns 0");
    destroy_register(r);

    // q_hadamard_row
    r = create_register(2);
    q_hadamard_row(r, 0, 2);
    assert_prob(r, 0, 1, Q_0_5, "Hadamard Row Q0");
    assert_prob(r, 1, 1, Q_0_5, "Hadamard Row Q1");
    destroy_register(r);

    // q_copy preserves non-trivial state independently
    r = create_register(1);
    q_hadamard(r, 0);
    QuantumRegister *r_copy = q_copy(r);
    q_hadamard(r, 0);
    assert_prob(r, 0, 0, Q_1_0, "Copy original mutated to |0>");
    assert_prob(r_copy, 0, 1, Q_0_5, "Copy preserves |+>");
    assert_amp(r_copy, 1, inv_s2, "Copy preserves amp[1]");
    destroy_register(r);
    destroy_register(r_copy);

    // q_fidelity: identical, orthogonal, and global phase
    r = create_register(1);
    q_hadamard(r, 0);
    QuantumRegister *r2 = create_register(1);
    q_hadamard(r2, 0);
    qfloat fid = q_fidelity(r, r2);
    assert_true(Q_ABS(fid - Q_1_0) < Q_TEST_TOLERANCE, "Fidelity(|+>, |+>) = 1.0");
    q_pauli_z(r2, 0);
    fid = q_fidelity(r, r2);
    assert_true(Q_ABS(fid - Q_0_0) < Q_TEST_TOLERANCE, "Fidelity(|+>, |->) = 0.0");
    destroy_register(r);
    destroy_register(r2);

    r = create_register(1);
    q_pauli_x(r, 0);
    r2 = create_register(1);
    q_pauli_y(r2, 0);
    fid = q_fidelity(r, r2);
    assert_true(Q_ABS(fid - Q_1_0) < Q_TEST_TOLERANCE, "Fidelity(|1>, i|1>) = 1.0");
    destroy_register(r);
    destroy_register(r2);

    // q_measure_partial
    r = create_register(2);
    q_hadamard(r, 0);
    const int qubits[1] = {0};
    qfloat *probs = q_measure_partial(r, qubits, 1);
    if (probs && Q_ABS(probs[0] - Q_0_5) < Q_TEST_TOLERANCE) {
        printf("[PASS] Measure partial P(0): %.2" Q_FMT "\n", probs[0]);
        tests_passed++;
    } else {
        printf("[FAIL] Measure partial\n");
        tests_failed++;
    }
    free(probs);
    destroy_register(r);

    // q_measure_basis (X, Y, Z, invalid)
    r = create_register(1);
    q_hadamard(r, 0);
    assert_true(q_measure_basis(r, 0, 0) == 0, "Measure X basis on |+> == 0");
    destroy_register(r);

    r = create_register(1);
    q_pauli_x(r, 0);
    q_hadamard(r, 0);
    assert_true(q_measure_basis(r, 0, 0) == 1, "Measure X basis on |-> == 1");
    destroy_register(r);

    r = create_register(1);
    q_hadamard(r, 0);
    q_phase(r, 0);
    assert_true(q_measure_basis(r, 0, 1) == 0, "Measure Y basis on S|+> == 0");
    destroy_register(r);

    r = create_register(1);
    q_hadamard(r, 0);
    q_p_dagger(r, 0);
    assert_true(q_measure_basis(r, 0, 1) == 1, "Measure Y basis on S†|+> == 1");
    destroy_register(r);

    r = create_register(1);
    q_pauli_x(r, 0);
    assert_true(q_measure_basis(r, 0, 2) == 1, "Measure Z basis on |1> == 1");
    assert_true(q_measure_basis(r, 0, 3) == -1, "Measure invalid basis 3 returns -1");
    assert_true(q_measure_basis(r, 0, -1) == -1, "Measure invalid basis -1 returns -1");
    destroy_register(r);

    // q_partial_trace on Bell state
    r = create_register(2);
    q_hadamard(r, 0);
    q_cnot(r, 0, 1);
    const int trace_q[1] = {1};
    const int remain_q[1] = {0};
    qfloat *pt = q_partial_trace(r, trace_q, 1, remain_q, 1);
    assert_true(pt && Q_ABS(pt[0] - Q_0_5) < Q_TEST_TOLERANCE && Q_ABS(pt[1] - Q_0_5) < Q_TEST_TOLERANCE,
                "Partial trace Bell state Q0 = {0.5, 0.5}");
    free(pt);
    destroy_register(r);

    // Negative / invalid index & bounds checks
    r = create_register(3);
    assert_true(q_pauli_x(r, -1) == 0, "q_pauli_x(-1) == 0");
    assert_true(q_cnot(r, -1, 0) == 0, "q_cnot(-1, 0) == 0");
    assert_true(q_swap(r, -1, -1) == 0, "q_swap(-1, -1) == 0");
    assert_true(q_ccnot(r, -1, 0, 1) == 0, "q_ccnot(-1, 0, 1) == 0");
    assert_true(q_fredkin(r, 0, -1, 2) == 0, "q_fredkin(0, -1, 2) == 0");
    assert_true(measure(r, -1) == -1, "measure(-1) == -1");
    assert_true(get_prob_zero(r, -1) == Q_0_0, "get_prob_zero(-1) == 0");
    assert_true(create_register(0) == NULL, "create_register(0) == NULL");
    assert_true(create_register(64) == NULL, "create_register(64) == NULL");
    destroy_register(r);
}

static void test_lifecycle_and_aliases(void) {
    printf("\n--- Lifecycle, Measurements & Aliases ---\n");

    // measure() deterministic and Bell state collapse
    QuantumRegister *r = create_register(1);
    assert_true(measure(r, 0) == 0, "measure(|0>) == 0");
    q_pauli_x(r, 0);
    assert_true(measure(r, 0) == 1, "measure(|1>) == 1");
    destroy_register(r);

    r = create_register(2);
    q_hadamard(r, 0);
    q_cnot(r, 0, 1);
    int m0 = measure(r, 0);
    assert_prob(r, 1, m0, Q_1_0, "Bell collapse forces Q1 to match Q0");
    assert_true(measure(r, 1) == m0, "Bell measurement Q1 == Q0");
    destroy_register(r);

    // q_measure_multiple() valid and invalid index (must not collapse on error)
    r = create_register(3);
    q_pauli_x(r, 0);
    q_pauli_x(r, 2);
    const int all_q[3] = {0, 1, 2};
    int *res = q_measure_multiple(r, all_q, 3);
    assert_true(res != NULL && res[0] == 1 && res[1] == 0 && res[2] == 1,
                "q_measure_multiple(|101>) == {1, 0, 1}");
    free(res);

    qc2_reset(r);
    q_hadamard(r, 0);
    const int bad_q[3] = {0, -1, 2};
    int *bad_res = q_measure_multiple(r, bad_q, 3);
    assert_true(bad_res == NULL, "q_measure_multiple invalid index returns NULL");
    free(bad_res);
    assert_prob(r, 0, 1, Q_0_5, "q_measure_multiple invalid index does not collapse state");
    destroy_register(r);

    // qc2_reset()
    r = create_register(3);
    q_walsh(r);
    qc2_reset(r);
    assert_amp(r, 0, Q_1_0, "qc2_reset restores amp[0] = 1");
    assert_prob(r, 0, 0, Q_1_0, "qc2_reset restores Q0=0");
    assert_prob(r, 1, 0, Q_1_0, "qc2_reset restores Q1=0");
    assert_prob(r, 2, 0, Q_1_0, "qc2_reset restores Q2=0");
    destroy_register(r);

    // qc2_seed() reproducibility
    r = create_register(1);
    int seq1[16];
    int seq2[16];
    qc2_seed(42);
    for (int i = 0; i < 16; i++) {
        qc2_reset(r);
        q_hadamard(r, 0);
        seq1[i] = measure(r, 0);
    }
    qc2_seed(42);
    int same = 1;
    for (int i = 0; i < 16; i++) {
        qc2_reset(r);
        q_hadamard(r, 0);
        seq2[i] = measure(r, 0);
        if (seq1[i] != seq2[i]) same = 0;
    }
    assert_true(same, "qc2_seed(42) reproduces identical 16-shot sequence");
    destroy_register(r);

    // Macro aliases
    r = create_register(3);
    q_i(r, 0);
    assert_prob(r, 0, 0, Q_1_0, "Alias q_i leaves |0> unchanged");
    q_swap_not(r, 0);
    q_swap_not(r, 0);
    assert_prob(r, 0, 1, Q_1_0, "Alias q_swap_not^2 = X");
    qc2_reset(r);
    q_pauli_x(r, 0);
    q_sqrt_cx(r, 0, 1);
    q_sqrt_cx(r, 0, 1);
    assert_prob(r, 1, 1, Q_1_0, "Alias q_sqrt_cx^2 = CNOT");
    qc2_reset(r);
    q_pauli_x(r, 0);
    q_pauli_x(r, 2);
    q_cswap(r, 0, 1, 2);
    assert_prob(r, 1, 1, Q_1_0, "Alias q_cswap swaps Q2->Q1");
    assert_prob(r, 2, 0, Q_1_0, "Alias q_cswap swaps Q2->Q1 (Q2=0)");
    qc2_reset(r);
    q_pauli_x(r, 0);
    q_pauli_x(r, 1);
    q_toffoli_gate(r, 0, 1, 2);
    assert_prob(r, 2, 1, Q_1_0, "Alias q_toffoli_gate (110 -> 111)");
    destroy_register(r);
}

static void test_edge_cases_and_safety(void) {
    printf("\n--- Edge Cases & Safety Regressions ---\n");

    QuantumRegister *r = create_register(3);

    // Non-finite angles must fail cleanly without crashing
    assert_true(q_rx(r, 0, (qfloat)NAN) == 0, "q_rx(NAN) == 0");
    assert_true(q_ry(r, 0, (qfloat)INFINITY) == 0, "q_ry(INF) == 0");
    assert_true(q_rz(r, 0, (qfloat)-INFINITY) == 0, "q_rz(-INF) == 0");
    assert_true(q_u1(r, 0, (qfloat)NAN) == 0, "q_u1(NAN) == 0");
    assert_true(q_u2(r, 0, (qfloat)NAN, Q_0_0) == 0, "q_u2(NAN, 0) == 0");
    assert_true(q_u3(r, 0, Q_0_0, (qfloat)NAN, Q_0_0) == 0, "q_u3(0, NAN, 0) == 0");
    assert_true(q_cp(r, 0, 1, (qfloat)INFINITY) == 0, "q_cp(INF) == 0");
    assert_true(q_crx(r, 0, 1, (qfloat)NAN) == 0, "q_crx(NAN) == 0");
    assert_true(q_cry(r, 0, 1, (qfloat)INFINITY) == 0, "q_cry(INF) == 0");
    assert_true(q_crz(r, 0, 1, (qfloat)NAN) == 0, "q_crz(NAN) == 0");
    assert_true(q_cu1(r, 0, 1, (qfloat)INFINITY) == 0, "q_cu1(INF) == 0");
    assert_true(q_rxx(r, 0, 1, (qfloat)INFINITY) == 0, "q_rxx(INF) == 0");
    assert_true(q_ryy(r, 0, 1, (qfloat)NAN) == 0, "q_ryy(NAN) == 0");
    assert_true(q_rzz(r, 0, 1, (qfloat)INFINITY) == 0, "q_rzz(INF) == 0");
    assert_true(q_ccp(r, 0, 1, 2, (qfloat)NAN) == 0, "q_ccp(NAN) == 0");

    // Extreme and tiny negative angles in trig table
    qc2_reset(r);
    assert_true(q_rx(r, 0, (qfloat)-1e-20) == 1, "q_rx(-1e-20) succeeds");
    assert_prob(r, 0, 0, Q_1_0, "q_rx(-1e-20) keeps |0>");
    qc2_reset(r);
    assert_true(q_rx(r, 0, (qfloat)1000.0 * Q_PI) == 1, "q_rx(1000*PI) succeeds");
    assert_prob(r, 0, 0, Q_1_0, "q_rx(1000*PI) keeps |0>");

    // Signed overflow guard in q_hadamard_row
    assert_true(q_hadamard_row(r, 1, INT_MAX) == 0, "q_hadamard_row(1, INT_MAX) == 0");

    // Consistent qubit1 == qubit2 rejection on 2-qubit gates
    assert_true(q_swap(r, 0, 0) == 0, "q_swap(0, 0) == 0");
    assert_true(q_iswap(r, 0, 0) == 0, "q_iswap(0, 0) == 0");

    // Strict partition validation in q_partial_trace
    const int dup_q[2] = {0, 0};
    const int one_q[1] = {1};
    const int q0[1] = {0};
    const int q2[1] = {2};
    assert_true(q_partial_trace(r, dup_q, 2, one_q, 1) == NULL, "q_partial_trace rejects duplicates");
    assert_true(q_partial_trace(r, q0, 1, q0, 1) == NULL, "q_partial_trace rejects overlap");
    assert_true(q_partial_trace(r, q0, 1, q2, 1) == NULL, "q_partial_trace rejects incomplete partition");
    destroy_register(r);

    // Zero-norm register probabilities and measurement
    r = create_register(1);
    r->amplitudes[0] = Q_0_0;
    assert_true(get_prob_zero(r, 0) == Q_0_0, "get_prob_zero(zero-norm) == 0");
    assert_true(get_prob_one(r, 0) == Q_0_0, "get_prob_one(zero-norm) == 0");
    assert_true(measure(r, 0) == -1, "measure(zero-norm) == -1");
    destroy_register(r);

    // Unnormalized state measurement collapses and normalizes cleanly to unit norm
    r = create_register(1);
    r->amplitudes[0] = Q_2_0;
    r->amplitudes[1] = Q_2_0;
    int m = measure(r, 0);
    assert_true(m == 0 || m == 1, "measure(unnormalized) returns 0 or 1");
    assert_amp(r, (size_t)m, Q_1_0, "measure(unnormalized) normalizes surviving amp to 1.0");
    assert_amp(r, (size_t)(1 - m), Q_0_0, "measure(unnormalized) zeroes orthogonal amp");
    destroy_register(r);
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

    printf("\n--------------------------\n");
    printf("Tests Passed: %d\n", tests_passed);
    printf("Tests Failed: %d\n", tests_failed);

    qc2_destroy();

    double end_time = get_time_sec();
    print_test_metrics(start_time, end_time);

    return (tests_failed == 0) ? 0 : 1;
}
