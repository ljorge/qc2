#include "../qc2.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#if defined(QC2_USE_OPENMP)
#include <omp.h>
#endif

// Simple wall-clock timer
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

int main(int argc, char **argv) {
    if (argc < 2) {
        printf("Usage: %s <num_qubits>\n", argv[0]);
        return 1;
    }

    int n_qubits = atoi(argv[1]);
    if (n_qubits < 1 || n_qubits > 30) {
        printf("Invalid number of qubits: %d (Must be 1-30)\n", n_qubits);
        return 1;
    }

    printf("========================================\n");
    printf(" QC Library Benchmark\n");
    printf("========================================\n");
    printf("Qubits: %d\n", n_qubits);
    size_t dim = 1ULL << n_qubits;
    printf("State Vector Size: %zu complex amplitudes\n", dim);
    printf("Memory: %.2f MB\n", (double)(dim * sizeof(qc2_complex)) / (1024.0 * 1024.0));

    // Config Info
    #if defined(QC2_USE_OPENCL)
        printf("Backend: OpenCL (GPU)\n");
    #elif defined(QC2_USE_OPENMP)
        printf("Backend: OpenMP (CPU Parallel)\n");
    #else
        printf("Backend: Single Thread (CPU)\n");
    #endif

    printf("Initializing Register... ");
    fflush(stdout);

    if (!qc2_init()) {
        fprintf(stderr, "Failed to init lib.\n");
        return 1;
    }

    double t0 = get_time_sec();
    Qc2Register *reg = qc2_create_register(n_qubits);
    double t_init = get_time_sec() - t0;
    if (!reg) {
        fprintf(stderr, "Failed to allocate memory.\n");
        qc2_destroy();
        return 1;
    }
    printf("Done (%.4fs)\n", t_init);

    // --- BENCHMARK ---
    // Apply a sequence of gates.
    // For fair benchmarking, we want O(N) gates or O(1) multi-qubit gates.
    // Let's do a layer of Hadamards (superposition) followed by some entangling gates.

    printf("Running Gates...\n");
    t0 = get_time_sec();

    // 1. Layer of Hadamards (N gates)
    for (int i = 0; i < n_qubits; i++) {
        qc2_hadamard(reg, i);
    }

    // 2. Chain of CNOTs (N-1 gates)
    for (int i = 0; i < n_qubits - 1; i++) {
        qc2_cnot(reg, i, i + 1);
    }

    // 3. Some rotations (N gates)
    for (int i = 0; i < n_qubits; i++) {
        qc2_rx(reg, i, QC2_0_5);
    }

    // Force synchronization if on GPU to include transfer time/execution completion
    #if defined(QC2_USE_OPENCL)
    // We can force a read to ensure sync
    qc2_get_prob_one(reg, 0);
    #endif

    double t_run = get_time_sec() - t0;
    int total_gates = n_qubits + (n_qubits - 1) + n_qubits;

    printf("----------------------------------------\n");
    printf("Total Gates: %d\n", total_gates);
    printf("Execution Time: %.4f seconds\n", t_run);
    if (t_run > 0.0) {
        printf("Throughput: %.2f gates/sec\n", (double)total_gates / t_run);
    } else {
        printf("Throughput: N/A (elapsed time too small)\n");
    }
    printf("========================================\n");

    qc2_destroy_register(reg);
    qc2_destroy();
    return 0;
}
