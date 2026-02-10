#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "fft.h"
#include "bn254_fr.h"

#define ITERATIONS 100

double get_time_ms() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1000000.0;
}

void bench_fft(size_t n, int iterations) {
    uint8_t scale = 0;
    size_t tmp = n;
    while (tmp > 1) { tmp >>= 1; scale++; }

    fft_settings_t *fs = fft_new(scale);
    if (!fs) {
        printf("Failed to allocate FFT settings for n=%zu\n", n);
        return;
    }

    fr_t *input = malloc(n * sizeof(fr_t));
    fr_t *output = malloc(n * sizeof(fr_t));
    fr_t *data = malloc(n * sizeof(fr_t));

    // Initialize
    for (size_t i = 0; i < n; i++) {
        fr_set_u64(&input[i], i + 1);
        fr_to_mont(&input[i], &input[i]);
    }

    // Warm up
    fft_forward(fs, output, input, n);

    // Benchmark recursive FFT
    double start = get_time_ms();
    for (int i = 0; i < iterations; i++) {
        fft_forward(fs, output, input, n);
    }
    double recursive_time = (get_time_ms() - start) / iterations;

    // Benchmark in-place FFT
    for (size_t i = 0; i < n; i++) {
        fr_set(&data[i], &input[i]);
    }

    start = get_time_ms();
    for (int i = 0; i < iterations; i++) {
        // Reset data
        for (size_t j = 0; j < n; j++) {
            fr_set(&data[j], &input[j]);
        }
        fft_forward_inplace(fs, data, n);
    }
    double inplace_time = (get_time_ms() - start) / iterations;

    printf("n=%6zu: recursive=%.3fms, inplace=%.3fms (%.1fx)\n",
           n, recursive_time, inplace_time, recursive_time / inplace_time);

    free(input);
    free(output);
    free(data);
    fft_free(fs);
}

int main() {
    printf("=== BN254 FFT Benchmark ===\n");
    printf("Iterations per size: %d\n\n", ITERATIONS);

    size_t sizes[] = {64, 256, 1024, 4096, 16384, 65536};
    int num_sizes = sizeof(sizes) / sizeof(sizes[0]);

    for (int i = 0; i < num_sizes; i++) {
        bench_fft(sizes[i], ITERATIONS);
    }

    printf("\nDone.\n");
    return 0;
}
