#include "bn254_fr.h"
#include <string.h>

// BN254 scalar field modulus: 21888242871839275222246405745257275088548364400416034343698204186575808495617
const fr_t FR_MODULUS = {{
    0x43e1f593f0000001ULL,
    0x2833e84879b97091ULL,
    0xb85045b68181585dULL,
    0x30644e72e131a029ULL
}};

const fr_t FR_ZERO = {{0, 0, 0, 0}};
const fr_t FR_ONE = {{1, 0, 0, 0}};

// Montgomery R^2 mod p for conversion
static const fr_t R2 = {{
    0x1bb8e645ae216da7ULL,
    0x53fe3ab1e35c59e3ULL,
    0x8c49833d53bb8085ULL,
    0x0216d0b17f4e44a5ULL
}};

// Montgomery R mod p
static const fr_t R = {{
    0xac96341c4ffffffbULL,
    0x36fc76959f60cd29ULL,
    0x666ea36f7879462eULL,
    0x0e0a77c19a07df2fULL
}};

// -p^(-1) mod 2^64
static const uint64_t INV = 0xc2e1f593efffffffULL;

void fr_set(fr_t *r, const fr_t *a) {
    memcpy(r->limbs, a->limbs, sizeof(a->limbs));
}

void fr_set_zero(fr_t *r) {
    memset(r->limbs, 0, sizeof(r->limbs));
}

void fr_set_one(fr_t *r) {
    r->limbs[0] = 1;
    r->limbs[1] = 0;
    r->limbs[2] = 0;
    r->limbs[3] = 0;
}

void fr_set_u64(fr_t *r, uint64_t v) {
    r->limbs[0] = v;
    r->limbs[1] = 0;
    r->limbs[2] = 0;
    r->limbs[3] = 0;
}

// Compare: returns 1 if a >= b, 0 otherwise
static int fr_gte(const fr_t *a, const fr_t *b) {
    for (int i = 3; i >= 0; i--) {
        if (a->limbs[i] > b->limbs[i]) return 1;
        if (a->limbs[i] < b->limbs[i]) return 0;
    }
    return 1; // equal
}

// Subtract b from a, result in r. Returns borrow.
static uint64_t fr_sub_internal(fr_t *r, const fr_t *a, const fr_t *b) {
    uint64_t borrow = 0;
    for (int i = 0; i < 4; i++) {
        uint64_t diff = a->limbs[i] - b->limbs[i] - borrow;
        borrow = (a->limbs[i] < b->limbs[i] + borrow) ? 1 : 0;
        if (a->limbs[i] == 0 && borrow && b->limbs[i] == 0xFFFFFFFFFFFFFFFFULL) {
            borrow = 1;
        }
        r->limbs[i] = diff;
    }
    return borrow;
}

// Add with carry
static uint64_t adc(uint64_t a, uint64_t b, uint64_t carry, uint64_t *result) {
    __uint128_t sum = (__uint128_t)a + (__uint128_t)b + (__uint128_t)carry;
    *result = (uint64_t)sum;
    return (uint64_t)(sum >> 64);
}

// Multiply and add with carry
static uint64_t mac(uint64_t a, uint64_t b, uint64_t c, uint64_t carry, uint64_t *result) {
    __uint128_t prod = (__uint128_t)a * (__uint128_t)b + (__uint128_t)c + (__uint128_t)carry;
    *result = (uint64_t)prod;
    return (uint64_t)(prod >> 64);
}

void fr_add(fr_t *r, const fr_t *a, const fr_t *b) {
    uint64_t carry = 0;
    for (int i = 0; i < 4; i++) {
        carry = adc(a->limbs[i], b->limbs[i], carry, &r->limbs[i]);
    }

    // Reduce if >= modulus
    if (carry || fr_gte(r, &FR_MODULUS)) {
        fr_sub_internal(r, r, &FR_MODULUS);
    }
}

void fr_sub(fr_t *r, const fr_t *a, const fr_t *b) {
    uint64_t borrow = fr_sub_internal(r, a, b);
    if (borrow) {
        // Add modulus back
        uint64_t carry = 0;
        for (int i = 0; i < 4; i++) {
            carry = adc(r->limbs[i], FR_MODULUS.limbs[i], carry, &r->limbs[i]);
        }
    }
}

void fr_neg(fr_t *r, const fr_t *a) {
    if (fr_is_zero(a)) {
        fr_set_zero(r);
    } else {
        fr_sub(r, &FR_MODULUS, a);
    }
}

// Montgomery multiplication
void fr_mul(fr_t *r, const fr_t *a, const fr_t *b) {
    uint64_t t[8] = {0};

    // Multiply
    for (int i = 0; i < 4; i++) {
        uint64_t carry = 0;
        for (int j = 0; j < 4; j++) {
            carry = mac(a->limbs[i], b->limbs[j], t[i+j], carry, &t[i+j]);
        }
        t[i+4] = carry;
    }

    // Montgomery reduction
    for (int i = 0; i < 4; i++) {
        uint64_t k = t[i] * INV;
        uint64_t carry = 0;
        for (int j = 0; j < 4; j++) {
            carry = mac(k, FR_MODULUS.limbs[j], t[i+j], carry, &t[i+j]);
        }

        // Propagate carry
        for (int j = i + 4; j < 8 && carry; j++) {
            carry = adc(t[j], 0, carry, &t[j]);
        }
    }

    // Copy result
    for (int i = 0; i < 4; i++) {
        r->limbs[i] = t[i+4];
    }

    // Final reduction
    if (fr_gte(r, &FR_MODULUS)) {
        fr_sub_internal(r, r, &FR_MODULUS);
    }
}

// Modular exponentiation (square-and-multiply)
static void fr_pow(fr_t *r, const fr_t *base, const uint64_t *exp, int exp_limbs) {
    fr_t result, b;
    fr_set(&result, &R); // Start with 1 in Montgomery form
    fr_set(&b, base);

    for (int i = 0; i < exp_limbs; i++) {
        uint64_t e = exp[i];
        for (int j = 0; j < 64; j++) {
            if (e & 1) {
                fr_mul(&result, &result, &b);
            }
            fr_mul(&b, &b, &b);
            e >>= 1;
        }
    }
    fr_set(r, &result);
}

// Modular inverse using Fermat's little theorem: a^(-1) = a^(p-2) mod p
void fr_inv(fr_t *r, const fr_t *a) {
    // p - 2 = 0x30644e72e131a029b85045b68181585d2833e84879b9709143e1f593efffffff
    uint64_t exp[4] = {
        0x43e1f593efffffffULL,
        0x2833e84879b97091ULL,
        0xb85045b68181585dULL,
        0x30644e72e131a029ULL
    };

    fr_pow(r, a, exp, 4);
}

bool fr_eq(const fr_t *a, const fr_t *b) {
    return (a->limbs[0] == b->limbs[0]) &&
           (a->limbs[1] == b->limbs[1]) &&
           (a->limbs[2] == b->limbs[2]) &&
           (a->limbs[3] == b->limbs[3]);
}

bool fr_is_zero(const fr_t *a) {
    return (a->limbs[0] == 0) &&
           (a->limbs[1] == 0) &&
           (a->limbs[2] == 0) &&
           (a->limbs[3] == 0);
}

void fr_to_mont(fr_t *r, const fr_t *a) {
    fr_mul(r, a, &R2);
}

void fr_from_mont(fr_t *r, const fr_t *a) {
    fr_t one = {{1, 0, 0, 0}};
    fr_mul(r, a, &one);
}
