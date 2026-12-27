#include "../qc2.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Parameters
#define N_QUBITS 5
#define FEATURE_DIM 20
#define K_NEIGHBORS 5
#define MIN_ACCURACY_PCT 70
#define MAX_SAMPLES 1000000

typedef struct {
    int id;
    float vector[FEATURE_DIM];
} TrainSample;

typedef struct {
    int true_label;
    float vector[FEATURE_DIM];
} TestSample;

typedef struct {
    int id;
    float score;
} Candidate;

// Globals
static TrainSample *train_data = NULL;
static int num_train_samples = 0;

static void encode_data(Qc2Register *reg, const float *vector) {
    if (!reg) return;

    double norm = 0.0;
    for (int i = 0; i < FEATURE_DIM; i++) {
        norm += vector[i] * vector[i];
    }
    norm = sqrt(norm);
    if (norm < 1e-9) norm = 1.0;

    memset(reg->amplitudes, 0, reg->dim * sizeof(qc2_complex));
    for (size_t i = 0; i < FEATURE_DIM; i++) {
        if (i < reg->dim) {
            reg->amplitudes[i] = qc2_cfrom_real((qc2_float)(vector[i] / norm));
        }
    }
}

static int load_training_set(const char *filename) {
    FILE *f = fopen(filename, "rb");
    if (!f) return 0;
    if (fread(&num_train_samples, sizeof(int), 1, f) != 1 ||
        num_train_samples <= 0 || num_train_samples > MAX_SAMPLES) {
        fclose(f);
        num_train_samples = 0;
        return 0;
    }

    printf("Loading %d training samples...\n", num_train_samples);
    train_data = (TrainSample *)malloc(sizeof(TrainSample) * (size_t)num_train_samples);
    if (!train_data) {
        fclose(f);
        num_train_samples = 0;
        return 0;
    }

    for (int i = 0; i < num_train_samples; i++) {
        if (fread(&train_data[i].id, sizeof(int), 1, f) != 1 ||
            fread(train_data[i].vector, sizeof(float), FEATURE_DIM, f) != FEATURE_DIM) {
            free(train_data);
            train_data = NULL;
            num_train_samples = 0;
            fclose(f);
            return 0;
        }
    }
    fclose(f);
    return 1;
}

static TestSample* load_test_samples(const char *filename, int *count) {
    FILE *f = fopen(filename, "rb");
    if (!f) return NULL;
    int n = 0;
    if (fread(&n, sizeof(int), 1, f) != 1 || n <= 0 || n > MAX_SAMPLES) {
        fclose(f);
        return NULL;
    }
    TestSample *samples = (TestSample *)malloc(sizeof(TestSample) * (size_t)n);
    if (!samples) {
        fclose(f);
        return NULL;
    }
    for (int i = 0; i < n; i++) {
        if (fread(&samples[i].true_label, sizeof(int), 1, f) != 1 ||
            fread(samples[i].vector, sizeof(float), FEATURE_DIM, f) != FEATURE_DIM) {
            free(samples);
            fclose(f);
            return NULL;
        }
    }
    *count = n;
    fclose(f);
    printf("Loaded %d test samples.\n", n);
    return samples;
}

static int compare_candidates(const void *a, const void *b) {
    const Candidate *cA = (const Candidate *)a;
    const Candidate *cB = (const Candidate *)b;
    if (cB->score > cA->score) return 1;
    if (cB->score < cA->score) return -1;
    return 0;
}

static int classify_knn(const Qc2Register *reg_input) {
    if (!reg_input || !train_data || num_train_samples <= 0) return -1;

    Candidate *results = (Candidate *)malloc(sizeof(Candidate) * (size_t)num_train_samples);
    if (!results) return -1;

    int alloc_failed = 0;

    #if defined(QC2_USE_OPENMP)
    #pragma omp parallel
    #endif
    {
        Qc2Register *reg_temp = qc2_create_register(N_QUBITS);
        if (!reg_temp) {
            #if defined(QC2_USE_OPENMP)
            #pragma omp critical
            #endif
            alloc_failed = 1;
        } else {
            int i;
            #if defined(QC2_USE_OPENMP)
            #pragma omp for
            #endif
            for (i = 0; i < num_train_samples; i++) {
                encode_data(reg_temp, train_data[i].vector);
                float fid = (float)qc2_fidelity(reg_input, reg_temp);
                results[i].id = train_data[i].id;
                results[i].score = fid;
            }
            qc2_destroy_register(reg_temp);
        }
    }

    if (alloc_failed) {
        free(results);
        return -1;
    }

    qsort(results, (size_t)num_train_samples, sizeof(Candidate), compare_candidates);

    int votes[256] = {0};
    float scores[256] = {0.0f};

    int k = K_NEIGHBORS;
    if (k > num_train_samples) k = num_train_samples;

    for (int i = 0; i < k; i++) {
        int id = results[i].id;
        if (id >= 0 && id < 256) {
            votes[id]++;
            scores[id] += results[i].score;
        }
    }

    int winner = -1;
    int max_votes = -1;
    float max_score = -1.0f;

    for (int i = 0; i < 256; i++) {
        if (votes[i] > max_votes) {
            max_votes = votes[i];
            winner = i;
            max_score = scores[i];
        } else if (votes[i] == max_votes && max_votes > 0) {
            if (scores[i] > max_score) {
                winner = i;
                max_score = scores[i];
            }
        }
    }

    free(results);
    return winner;
}

int main(void) {
    printf("=== Real Dataset QML (Using QC Library: Quantum k-NN / Amplitude Encoding) ===\n");

    if (!qc2_init()) {
        fprintf(stderr, "Failed to init QC lib.\n");
        return 1;
    }

    if (!load_training_set("tests/data/train_samples.bin")) {
        fprintf(stderr, "Failed to load training set. Run preprocess_qml.py first.\n");
        qc2_destroy();
        return 1;
    }

    int num_samples = 0;
    TestSample *samples = load_test_samples("tests/data/test_samples.bin", &num_samples);
    if (!samples) {
        fprintf(stderr, "Failed to load test samples.\n");
        free(train_data);
        train_data = NULL;
        qc2_destroy();
        return 1;
    }

    Qc2Register *reg_input = qc2_create_register(N_QUBITS);
    if (!reg_input) {
        fprintf(stderr, "Failed to allocate input register.\n");
        free(train_data);
        train_data = NULL;
        free(samples);
        qc2_destroy();
        return 1;
    }

    int correct = 0;
    int limit_test = 20;
    if (limit_test > num_samples) limit_test = num_samples;

    printf("Running classification on first %d samples...\n", limit_test);

    for (int s = 0; s < limit_test; s++) {
        printf("\n--- Sample %d (True: '%c') ---\n", s + 1, (char)samples[s].true_label);
        encode_data(reg_input, samples[s].vector);
        int predicted_id = classify_knn(reg_input);
        printf("Predicted: '%c'\n", (char)predicted_id);
        if (predicted_id == samples[s].true_label) {
            printf("[PASS]\n");
            correct++;
        } else {
            printf("[FAIL]\n");
        }
    }

    printf("\nAccuracy: %d / %d (%.2f%%)\n",
           correct, limit_test, ((float)correct) / ((float)limit_test) * 100.0f);

    int passed = (correct * 100 >= limit_test * MIN_ACCURACY_PCT);

    qc2_destroy_register(reg_input);
    free(train_data);
    train_data = NULL;
    free(samples);
    qc2_destroy();

    return passed ? 0 : 1;
}
