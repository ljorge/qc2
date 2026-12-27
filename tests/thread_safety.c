#include "qc2.h"
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#if defined(_WIN32)
#include <windows.h>
#else
#include <pthread.h>
#endif

#define QC2_THREAD_TEST_COUNT 8
#define QC2_THREAD_TEST_ITERS 20

typedef struct {
    int id;
    int ok;
    const char *err;
} Qc2ThreadCtx;

static void run_worker_body(Qc2ThreadCtx *ctx) {
    ctx->ok = 0;
    ctx->err = NULL;

    for (int iter = 0; iter < QC2_THREAD_TEST_ITERS; iter++) {
        // Concurrent initialization (atomic_flag/Interlocked lock, trig table lazy init, thread-local RNG seed)
        if (!qc2_init()) {
            ctx->err = "qc2_init failed";
            return;
        }

        Qc2Register *reg = qc2_create_register(4);
        if (!reg) {
            ctx->err = "qc2_create_register failed";
            return;
        }

        qc2_float angle = QC2_PI * (qc2_float)(ctx->id + iter + 1) / (qc2_float)16.0;
        if (!qc2_hadamard(reg, 0) ||
            !qc2_rx(reg, 1, angle) ||
            !qc2_ry(reg, 2, angle * QC2_0_5) ||
            !qc2_rz(reg, 3, -angle) ||
            !qc2_u3(reg, 0, angle * QC2_0_25, angle, -angle * QC2_0_5) ||
            !qc2_cnot(reg, 0, 1) ||
            !qc2_toffoli(reg, 0, 1, 2)) {
            ctx->err = "gate application failed";
            qc2_destroy_register(reg);
            return;
        }

        Qc2Register *copy = qc2_copy(reg);
        if (!copy) {
            ctx->err = "qc2_copy failed";
            qc2_destroy_register(reg);
            return;
        }

        qc2_float fid = qc2_fidelity(reg, copy);
        if (QC2_ABS(fid - QC2_1_0) > QC2_TEST_TOLERANCE) {
            ctx->err = "fidelity mismatch on cloned state";
            qc2_destroy_register(copy);
            qc2_destroy_register(reg);
            return;
        }

        const int traced[2] = {2, 3};
        const int remaining[2] = {0, 1};
        qc2_float *pt = qc2_partial_trace(reg, traced, 2, remaining, 2);
        if (!pt) {
            ctx->err = "qc2_partial_trace failed";
            qc2_destroy_register(copy);
            qc2_destroy_register(reg);
            return;
        }
        qc2_float pt_sum = pt[0] + pt[1] + pt[2] + pt[3];
        free(pt);
        if (QC2_ABS(pt_sum - QC2_1_0) > QC2_TEST_TOLERANCE) {
            ctx->err = "partial trace probability sum != 1";
            qc2_destroy_register(copy);
            qc2_destroy_register(reg);
            return;
        }

        qc2_float p0 = qc2_get_prob_zero(reg, 0);
        qc2_float p1 = qc2_get_prob_one(reg, 0);
        if (QC2_ABS((p0 + p1) - QC2_1_0) > QC2_TEST_TOLERANCE) {
            ctx->err = "p0 + p1 != 1";
            qc2_destroy_register(copy);
            qc2_destroy_register(reg);
            return;
        }

        int m0 = qc2_measure(reg, 0);
        int mb = qc2_measure_basis(copy, 1, iter % 3);
        if ((m0 != 0 && m0 != 1) || (mb != 0 && mb != 1)) {
            ctx->err = "measurement returned invalid result";
            qc2_destroy_register(copy);
            qc2_destroy_register(reg);
            return;
        }

        qc2_destroy_register(copy);
        qc2_destroy_register(reg);
    }

    ctx->ok = 1;
}

#if defined(_WIN32)
static DWORD WINAPI worker_fn(LPVOID arg) {
    run_worker_body((Qc2ThreadCtx *)arg);
    return 0;
}
#else
static void* worker_fn(void *arg) {
    run_worker_body((Qc2ThreadCtx *)arg);
    return NULL;
}
#endif

typedef struct {
    uint64_t bits;
    int ok;
} Qc2RngThreadCtx;

static void run_rng_worker_body(Qc2RngThreadCtx *ctx) {
    ctx->bits = 0;
    ctx->ok = 0;
    Qc2Register *reg = qc2_create_register(1);
    if (!reg) return;
    for (int i = 0; i < 64; i++) {
        qc2_reset(reg);
        if (!qc2_hadamard(reg, 0)) {
            qc2_destroy_register(reg);
            return;
        }
        int m = qc2_measure(reg, 0);
        if (m != 0 && m != 1) {
            qc2_destroy_register(reg);
            return;
        }
        if (m == 1) ctx->bits |= ((uint64_t)1 << i);
    }
    qc2_destroy_register(reg);
    ctx->ok = 1;
}

#if defined(_WIN32)
static DWORD WINAPI rng_worker_fn(LPVOID arg) {
    run_rng_worker_body((Qc2RngThreadCtx *)arg);
    return 0;
}
#else
static void* rng_worker_fn(void *arg) {
    run_rng_worker_body((Qc2RngThreadCtx *)arg);
    return NULL;
}
#endif

int main(void) {
    Qc2ThreadCtx ctx[QC2_THREAD_TEST_COUNT];
#if defined(_WIN32)
    HANDLE threads[QC2_THREAD_TEST_COUNT];
#else
    pthread_t threads[QC2_THREAD_TEST_COUNT];
#endif

    printf("Thread Safety Test (%d threads x %d iterations)\n",
           QC2_THREAD_TEST_COUNT, QC2_THREAD_TEST_ITERS);

    for (int i = 0; i < QC2_THREAD_TEST_COUNT; i++) {
        ctx[i].id = i;
        ctx[i].ok = 0;
        ctx[i].err = NULL;
#if defined(_WIN32)
        threads[i] = CreateThread(NULL, 0, worker_fn, &ctx[i], 0, NULL);
        if (!threads[i]) {
            fprintf(stderr, "Failed to create thread %d\n", i);
            for (int j = 0; j < i; j++) {
                WaitForSingleObject(threads[j], INFINITE);
                CloseHandle(threads[j]);
            }
            qc2_destroy();
            return 1;
        }
#else
        if (pthread_create(&threads[i], NULL, worker_fn, &ctx[i]) != 0) {
            fprintf(stderr, "Failed to create thread %d\n", i);
            for (int j = 0; j < i; j++) {
                pthread_join(threads[j], NULL);
            }
            qc2_destroy();
            return 1;
        }
#endif
    }

    int all_ok = 1;
    for (int i = 0; i < QC2_THREAD_TEST_COUNT; i++) {
#if defined(_WIN32)
        WaitForSingleObject(threads[i], INFINITE);
        CloseHandle(threads[i]);
#else
        pthread_join(threads[i], NULL);
#endif
        if (!ctx[i].ok) {
            fprintf(stderr, "[FAIL] Thread %d: %s\n", i, ctx[i].err ? ctx[i].err : "unknown error");
            all_ok = 0;
        }
    }

    if (!all_ok) {
        qc2_destroy();
        return 1;
    }

    // Phase 2: secondary threads that do NOT call qc2_init() or qc2_seed()
    // must still lazy-seed independent RNG sequences.
    Qc2RngThreadCtx rng_ctx[4];
#if defined(_WIN32)
    HANDLE rng_threads[4];
#else
    pthread_t rng_threads[4];
#endif
    for (int i = 0; i < 4; i++) {
        rng_ctx[i].bits = 0;
        rng_ctx[i].ok = 0;
#if defined(_WIN32)
        rng_threads[i] = CreateThread(NULL, 0, rng_worker_fn, &rng_ctx[i], 0, NULL);
        if (!rng_threads[i]) {
            fprintf(stderr, "Failed to create RNG thread %d\n", i);
            for (int j = 0; j < i; j++) {
                WaitForSingleObject(rng_threads[j], INFINITE);
                CloseHandle(rng_threads[j]);
            }
            qc2_destroy();
            return 1;
        }
#else
        if (pthread_create(&rng_threads[i], NULL, rng_worker_fn, &rng_ctx[i]) != 0) {
            fprintf(stderr, "Failed to create RNG thread %d\n", i);
            for (int j = 0; j < i; j++) {
                pthread_join(rng_threads[j], NULL);
            }
            qc2_destroy();
            return 1;
        }
#endif
    }
    int rng_ok = 1;
    for (int i = 0; i < 4; i++) {
#if defined(_WIN32)
        WaitForSingleObject(rng_threads[i], INFINITE);
        CloseHandle(rng_threads[i]);
#else
        pthread_join(rng_threads[i], NULL);
#endif
        if (!rng_ctx[i].ok) rng_ok = 0;
    }
    if (!rng_ok) {
        fprintf(stderr, "[FAIL] Lazy per-thread RNG worker failed\n");
        qc2_destroy();
        return 1;
    }
    int all_same = 1;
    for (int i = 1; i < 4; i++) {
        if (rng_ctx[i].bits != rng_ctx[0].bits) {
            all_same = 0;
            break;
        }
    }
    if (all_same) {
        fprintf(stderr, "[FAIL] All 4 secondary threads produced identical RNG sequences\n");
        qc2_destroy();
        return 1;
    }

    qc2_destroy();

    printf("SUCCESS: All %d threads completed without errors (lazy per-thread RNG verified).\n", QC2_THREAD_TEST_COUNT);
    return 0;
}
