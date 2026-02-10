#include "fft.h"
#include <stdlib.h>
#include <string.h>

// Primitive root of unity for BN254 (generator for multiplicative group)
// omega = 5^((p-1)/2^32) where p is the field modulus
static const fr_t OMEGA = {{
    0x5c3ed0c6f6ac6359ULL,
    0x2ace75d94dd17347ULL,
    0x0a27fb246c7729eeULL,
    0x2e8f26e1e6e0f5a7ULL
}};

// Check if n is a power of 2
static int is_power_of_2(size_t n) {
    return n && !(n & (n - 1));
}

// Get log2 of n (n must be power of 2)
static uint8_t log2_size(size_t n) {
    uint8_t log = 0;
    while (n > 1) {
        n >>= 1;
        log++;
    }
    return log;
}

// Bit-reverse an index
static size_t bit_reverse(size_t i, uint8_t bits) {
    size_t rev = 0;
    for (uint8_t j = 0; j < bits; j++) {
        rev = (rev << 1) | (i & 1);
        i >>= 1;
    }
    return rev;
}

// Compute root of unity for given size: omega^(max_width/n)
static void compute_root_of_unity(fr_t *root, size_t n, size_t max_width, const fr_t *omega) {
    size_t exp = max_width / n;

    // omega^exp via square and multiply
    fr_t base, result;
    fr_set(&base, omega);
    fr_set_one(&result);
    fr_to_mont(&result, &result);

    while (exp > 0) {
        if (exp & 1) {
            fr_mul(&result, &result, &base);
        }
        fr_mul(&base, &base, &base);
        exp >>= 1;
    }
    fr_set(root, &result);
}

fft_settings_t* fft_new(uint8_t max_scale) {
    if (max_scale > 32) return NULL;

    size_t max_width = (size_t)1 << max_scale;

    fft_settings_t *fs = malloc(sizeof(fft_settings_t));
    if (!fs) return NULL;

    fs->max_width = max_width;
    fs->roots = malloc(max_width * sizeof(fr_t));
    fs->inv_roots = malloc(max_width * sizeof(fr_t));

    if (!fs->roots || !fs->inv_roots) {
        fft_free(fs);
        return NULL;
    }

    // Precompute roots of unity
    // omega_n = omega^(max_width/n) for each n

    // Start with omega in Montgomery form
    fr_t omega_mont;
    fr_to_mont(&omega_mont, &OMEGA);

    // Compute omega for max_width
    fr_t root;
    compute_root_of_unity(&root, max_width, (size_t)1 << 32, &omega_mont);

    // Fill roots table: roots[i] = omega^i
    fr_set_one(&fs->roots[0]);
    fr_to_mont(&fs->roots[0], &fs->roots[0]);

    for (size_t i = 1; i < max_width; i++) {
        fr_mul(&fs->roots[i], &fs->roots[i-1], &root);
    }

    // Inverse roots: inv_roots[i] = omega^(-i)
    fr_t inv_root;
    fr_inv(&inv_root, &root);

    fr_set_one(&fs->inv_roots[0]);
    fr_to_mont(&fs->inv_roots[0], &fs->inv_roots[0]);

    for (size_t i = 1; i < max_width; i++) {
        fr_mul(&fs->inv_roots[i], &fs->inv_roots[i-1], &inv_root);
    }

    return fs;
}

void fft_free(fft_settings_t *fs) {
    if (fs) {
        free(fs->roots);
        free(fs->inv_roots);
        free(fs);
    }
}

// Core FFT butterfly operation (Cooley-Tukey)
static void fft_core(fr_t *out, const fr_t *in, size_t n, size_t stride,
                     const fr_t *roots, size_t root_stride) {
    if (n == 1) {
        fr_set(&out[0], &in[0]);
        return;
    }

    size_t half = n / 2;

    // Recursive calls for even and odd indices
    fft_core(out, in, half, stride * 2, roots, root_stride * 2);
    fft_core(out + half, in + stride, half, stride * 2, roots, root_stride * 2);

    // Butterfly operations
    for (size_t i = 0; i < half; i++) {
        fr_t t;
        fr_mul(&t, &roots[i * root_stride], &out[half + i]);

        fr_t u;
        fr_set(&u, &out[i]);

        fr_add(&out[i], &u, &t);
        fr_sub(&out[half + i], &u, &t);
    }
}

// Iterative in-place FFT (more cache-friendly)
static void fft_inplace_core(fr_t *data, size_t n, const fr_t *roots, size_t max_width) {
    uint8_t log_n = log2_size(n);

    // Bit-reverse permutation
    for (size_t i = 0; i < n; i++) {
        size_t j = bit_reverse(i, log_n);
        if (i < j) {
            fr_t tmp;
            fr_set(&tmp, &data[i]);
            fr_set(&data[i], &data[j]);
            fr_set(&data[j], &tmp);
        }
    }

    // Butterfly stages
    for (size_t len = 2; len <= n; len *= 2) {
        size_t half = len / 2;
        size_t root_stride = max_width / len;

        for (size_t start = 0; start < n; start += len) {
            for (size_t i = 0; i < half; i++) {
                fr_t t;
                fr_mul(&t, &roots[i * root_stride], &data[start + half + i]);

                fr_t u;
                fr_set(&u, &data[start + i]);

                fr_add(&data[start + i], &u, &t);
                fr_sub(&data[start + half + i], &u, &t);
            }
        }
    }
}

int fft_forward(const fft_settings_t *fs, fr_t *out, const fr_t *in, size_t n) {
    if (!fs || !out || !in) return -1;
    if (!is_power_of_2(n)) return -1;
    if (n > fs->max_width) return -1;

    size_t stride = fs->max_width / n;
    fft_core(out, in, n, 1, fs->roots, stride);

    return 0;
}

int fft_inverse(const fft_settings_t *fs, fr_t *out, const fr_t *in, size_t n) {
    if (!fs || !out || !in) return -1;
    if (!is_power_of_2(n)) return -1;
    if (n > fs->max_width) return -1;

    size_t stride = fs->max_width / n;
    fft_core(out, in, n, 1, fs->inv_roots, stride);

    // Scale by 1/n
    fr_t inv_n;
    fr_set_u64(&inv_n, n);
    fr_to_mont(&inv_n, &inv_n);
    fr_inv(&inv_n, &inv_n);

    for (size_t i = 0; i < n; i++) {
        fr_mul(&out[i], &out[i], &inv_n);
    }

    return 0;
}

int fft_forward_inplace(const fft_settings_t *fs, fr_t *data, size_t n) {
    if (!fs || !data) return -1;
    if (!is_power_of_2(n)) return -1;
    if (n > fs->max_width) return -1;

    fft_inplace_core(data, n, fs->roots, fs->max_width);
    return 0;
}

int fft_inverse_inplace(const fft_settings_t *fs, fr_t *data, size_t n) {
    if (!fs || !data) return -1;
    if (!is_power_of_2(n)) return -1;
    if (n > fs->max_width) return -1;

    fft_inplace_core(data, n, fs->inv_roots, fs->max_width);

    // Scale by 1/n
    fr_t inv_n;
    fr_set_u64(&inv_n, n);
    fr_to_mont(&inv_n, &inv_n);
    fr_inv(&inv_n, &inv_n);

    for (size_t i = 0; i < n; i++) {
        fr_mul(&data[i], &data[i], &inv_n);
    }

    return 0;
}
