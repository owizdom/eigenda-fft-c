#ifndef FFT_H
#define FFT_H

#include "bn254_fr.h"
#include <stddef.h>

// FFT context with precomputed roots of unity
typedef struct {
    size_t max_width;
    fr_t *roots;         // roots of unity
    fr_t *inv_roots;     // inverse roots
} fft_settings_t;

// Initialize FFT settings for given max scale (2^max_scale elements)
fft_settings_t* fft_new(uint8_t max_scale);
void fft_free(fft_settings_t *fs);

// Forward FFT: time domain -> frequency domain
int fft_forward(const fft_settings_t *fs, fr_t *out, const fr_t *in, size_t n);

// Inverse FFT: frequency domain -> time domain
int fft_inverse(const fft_settings_t *fs, fr_t *out, const fr_t *in, size_t n);

// In-place FFT
int fft_forward_inplace(const fft_settings_t *fs, fr_t *data, size_t n);
int fft_inverse_inplace(const fft_settings_t *fs, fr_t *data, size_t n);

#endif
