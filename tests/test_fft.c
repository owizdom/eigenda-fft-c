#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "fft.h"
#include "bn254_fr.h"

#define ASSERT(cond, msg) do { \
    if (!(cond)) { \
        printf("FAIL: %s\n", msg); \
        return 1; \
    } \
} while(0)

// Test basic field operations
int test_field_ops() {
    printf("Testing field operations...\n");

    fr_t a, b, c;

    // Test add: 3 + 5 = 8
    fr_set_u64(&a, 3);
    fr_set_u64(&b, 5);
    fr_add(&c, &a, &b);
    ASSERT(c.limbs[0] == 8 && c.limbs[1] == 0, "3 + 5 = 8");

    // Test sub: 10 - 3 = 7
    fr_set_u64(&a, 10);
    fr_set_u64(&b, 3);
    fr_sub(&c, &a, &b);
    ASSERT(c.limbs[0] == 7 && c.limbs[1] == 0, "10 - 3 = 7");

    // Test mul in Montgomery form: 3 * 5 = 15
    fr_set_u64(&a, 3);
    fr_set_u64(&b, 5);
    fr_to_mont(&a, &a);
    fr_to_mont(&b, &b);
    fr_mul(&c, &a, &b);
    fr_from_mont(&c, &c);
    ASSERT(c.limbs[0] == 15 && c.limbs[1] == 0, "3 * 5 = 15");

    // Test inverse: a * a^(-1) = 1
    fr_set_u64(&a, 7);
    fr_to_mont(&a, &a);
    fr_inv(&b, &a);
    fr_mul(&c, &a, &b);
    fr_from_mont(&c, &c);
    ASSERT(c.limbs[0] == 1 && c.limbs[1] == 0, "7 * 7^(-1) = 1");

    printf("  PASS\n");
    return 0;
}

// Test FFT roundtrip: ifft(fft(x)) = x
int test_fft_roundtrip() {
    printf("Testing FFT roundtrip...\n");

    fft_settings_t *fs = fft_new(4); // max 16 elements
    ASSERT(fs != NULL, "FFT settings allocation");

    size_t n = 8;
    fr_t input[8], output[8], recovered[8];

    // Initialize with known values
    for (size_t i = 0; i < n; i++) {
        fr_set_u64(&input[i], i + 1);
        fr_to_mont(&input[i], &input[i]);
    }

    // Forward FFT
    int ret = fft_forward(fs, output, input, n);
    ASSERT(ret == 0, "Forward FFT success");

    // Inverse FFT
    ret = fft_inverse(fs, recovered, output, n);
    ASSERT(ret == 0, "Inverse FFT success");

    // Check recovery
    for (size_t i = 0; i < n; i++) {
        ASSERT(fr_eq(&input[i], &recovered[i]), "Roundtrip recovery");
    }

    fft_free(fs);
    printf("  PASS\n");
    return 0;
}

// Test in-place FFT
int test_fft_inplace() {
    printf("Testing in-place FFT...\n");

    fft_settings_t *fs = fft_new(4);
    ASSERT(fs != NULL, "FFT settings allocation");

    size_t n = 8;
    fr_t data[8], original[8];

    // Initialize
    for (size_t i = 0; i < n; i++) {
        fr_set_u64(&data[i], i + 1);
        fr_to_mont(&data[i], &data[i]);
        fr_set(&original[i], &data[i]);
    }

    // Forward in-place
    int ret = fft_forward_inplace(fs, data, n);
    ASSERT(ret == 0, "Forward in-place FFT");

    // Inverse in-place
    ret = fft_inverse_inplace(fs, data, n);
    ASSERT(ret == 0, "Inverse in-place FFT");

    // Check recovery
    for (size_t i = 0; i < n; i++) {
        ASSERT(fr_eq(&data[i], &original[i]), "In-place roundtrip");
    }

    fft_free(fs);
    printf("  PASS\n");
    return 0;
}

// Test larger FFT
int test_fft_large() {
    printf("Testing large FFT (1024 elements)...\n");

    fft_settings_t *fs = fft_new(10);
    ASSERT(fs != NULL, "FFT settings allocation");

    size_t n = 1024;
    fr_t *input = malloc(n * sizeof(fr_t));
    fr_t *output = malloc(n * sizeof(fr_t));
    fr_t *recovered = malloc(n * sizeof(fr_t));
    ASSERT(input && output && recovered, "Memory allocation");

    // Initialize
    for (size_t i = 0; i < n; i++) {
        fr_set_u64(&input[i], (i * 17 + 3) % 1000);
        fr_to_mont(&input[i], &input[i]);
    }

    // Roundtrip
    fft_forward(fs, output, input, n);
    fft_inverse(fs, recovered, output, n);

    // Verify
    for (size_t i = 0; i < n; i++) {
        ASSERT(fr_eq(&input[i], &recovered[i]), "Large FFT roundtrip");
    }

    free(input);
    free(output);
    free(recovered);
    fft_free(fs);
    printf("  PASS\n");
    return 0;
}

int main() {
    printf("=== BN254 FFT Tests ===\n\n");

    int failed = 0;
    failed += test_field_ops();
    failed += test_fft_roundtrip();
    failed += test_fft_inplace();
    failed += test_fft_large();

    printf("\n");
    if (failed == 0) {
        printf("All tests passed!\n");
    } else {
        printf("%d test(s) failed.\n", failed);
    }

    return failed;
}
