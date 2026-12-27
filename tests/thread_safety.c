#include "../qc2.h"
#include <stdio.h>
#include <stdlib.h>

#if !defined(_WIN32)
#include <pthread.h>

#define QC2_THREAD_TEST_COUNT 8
#define QC2_THREAD_TEST_ITERS 20

typedef struct {
    int id;
    int ok;
    const char *err;
} Qc2ThreadCtx;

static void* worker_fn(void *arg) {
    Qc2ThreadCtx *ctx = (Qc2ThreadCtx *)arg;
    ctx->ok = 0;
    ctx->err = NULL;

    for (int iter = 0; iter < QC2_THREAD_TEST_ITERS; iter++) {
        // Concurrent initialization (atomic_flag lock, trig table lazy init, _Thread_local RNG seed)
        if (!qc2_init()) {
            ctx->err = "qc2_init failed";
            return NULL;
        }

        Qc2Register *reg = qc2_create_register(4);
        if (!reg) {
            ctx->err = "qc2_create_register failed";
            return NULL;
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
            return NULL;
        }

        Qc2Register *copy = qc2_copy(reg);
        if (!copy) {
            ctx->err = "qc2_copy failed";
            qc2_destroy_register(reg);
            return NULL;
        }

        qc2_float fid = qc2_fidelity(reg, copy);
        if (QC2_ABS(fid - QC2_1_0) > QC2_TEST_TOLERANCE) {
            ctx->err = "fidelity mismatch on cloned state";
            qc2_destroy_register(copy);
            qc2_destroy_register(reg);
            return NULL;
        }

        const int traced[2] = {2, 3};
        const int remaining[2] = {0, 1};
        qc2_float *pt = qc2_partial_trace(reg, traced, 2, remaining, 2);
        if (!pt) {
            ctx->err = "qc2_partial_trace failed";
            qc2_destroy_register(copy);
            qc2_destroy_register(reg);
            return NULL;
        }
        qc2_float pt_sum = pt[0] + pt[1] + pt[2] + pt[3];
        free(pt);
        if (QC2_ABS(pt_sum - QC2_1_0) > QC2_TEST_TOLERANCE) {
            ctx->err = "partial trace probability sum != 1";
            qc2_destroy_register(copy);
            qc2_destroy_register(reg);
            return NULL;
        }

        qc2_float p0 = qc2_get_prob_zero(reg, 0);
        qc2_float p1 = qc2_get_prob_one(reg, 0);
        if (QC2_ABS((p0 + p1) - QC2_1_0) > QC2_TEST_TOLERANCE) {
            ctx->err = "p0 + p1 != 1";
            qc2_destroy_register(copy);
            qc2_destroy_register(reg);
            return NULL;
        }

        int m0 = qc2_measure(reg, 0);
        int mb = qc2_measure_basis(copy, 1, iter % 3);
        if ((m0 != 0 && m0 != 1) || (mb != 0 && mb != 1)) {
            ctx->err = "measurement returned invalid result";
            qc2_destroy_register(copy);
            qc2_destroy_register(reg);
            return NULL;
        }

        qc2_destroy_register(copy);
        qc2_destroy_register(reg);
    }

    ctx->ok = 1;
    return NULL;
}

int main(void) {
    pthread_t threads[QC2_THREAD_TEST_COUNT];
    Qc2ThreadCtx ctx[QC2_THREAD_TEST_COUNT];

    printf("Thread Safety Test (%d threads x %d iterations)\n",
           QC2_THREAD_TEST_COUNT, QC2_THREAD_TEST_ITERS);

    for (int i = 0; i < QC2_THREAD_TEST_COUNT; i++) {
        ctx[i].id = i;
        ctx[i].ok = 0;
        ctx[i].err = NULL;
        if (pthread_create(&threads[i], NULL, worker_fn, &ctx[i]) != 0) {
            fprintf(stderr, "Failed to create thread %d\n", i);
            for (int j = 0; j < i; j++) {
                pthread_join(threads[j], NULL);
            }
            qc2_destroy();
            return 1;
        }
    }

    int all_ok = 1;
    for (int i = 0; i < QC2_THREAD_TEST_COUNT; i++) {
        pthread_join(threads[i], NULL);
        if (!ctx[i].ok) {
            fprintf(stderr, "[FAIL] Thread %d: %s\n", i, ctx[i].err ? ctx[i].err : "unknown error");
            all_ok = 0;
        }
    }

    qc2_destroy();

    if (!all_ok) {
        return 1;
    }

    printf("SUCCESS: All %d threads completed without errors.\n", QC2_THREAD_TEST_COUNT);
    return 0;
}

#else
int main(void) {
    printf("SKIP: thread_safety test requires POSIX pthreads.\n");
    return 0;
}
#endif
