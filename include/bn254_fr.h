#ifndef BN254_FR_H
#define BN254_FR_H

#include <stdint.h>
#include <stdbool.h>

// BN254 scalar field element (256-bit, 4 x 64-bit limbs)
// Prime: 21888242871839275222246405745257275088548364400416034343698204186575808495617
typedef struct {
    uint64_t limbs[4];
} fr_t;

// Field modulus
extern const fr_t FR_MODULUS;
extern const fr_t FR_ZERO;
extern const fr_t FR_ONE;

// Basic operations
void fr_set(fr_t *r, const fr_t *a);
void fr_set_zero(fr_t *r);
void fr_set_one(fr_t *r);
void fr_set_u64(fr_t *r, uint64_t v);

// Arithmetic
void fr_add(fr_t *r, const fr_t *a, const fr_t *b);
void fr_sub(fr_t *r, const fr_t *a, const fr_t *b);
void fr_mul(fr_t *r, const fr_t *a, const fr_t *b);
void fr_neg(fr_t *r, const fr_t *a);
void fr_inv(fr_t *r, const fr_t *a);

// Comparison
bool fr_eq(const fr_t *a, const fr_t *b);
bool fr_is_zero(const fr_t *a);

// Montgomery form conversion
void fr_to_mont(fr_t *r, const fr_t *a);
void fr_from_mont(fr_t *r, const fr_t *a);

#endif
