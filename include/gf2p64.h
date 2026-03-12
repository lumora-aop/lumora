#ifndef GF2P64_H
#define GF2P64_H

#include <err.h>
#include <immintrin.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * GF(2^64) constants for multiplication with primitive polynomial
 * ` a^64 + a^4 + a^3 + a + 1` and generator `a`.
 *
 * Its modular reduction constant is
 * (1<<4) | (1<<3) | (1<<1) | (1<<0) = 0x1b.
 */
#define GF2P64_MODPOLY 0x1bULL
// Integer representation of `a`.
#define GF2P64_GEN 0x2ULL
// Integer representation of `a^-1`.
#define GF2P64_GENINV 0x800000000000000dULL


uint64_t gf2p64_mulgen(uint64_t a);
uint64_t gf2p64_mulgeninv(uint64_t a);
uint64_t gf2p64_inv(uint64_t x);

/*
 * Computes the degree of `x`, an element of GF(2)[X] seen as an 64-bit unsigned
 * integer. This consists in the offset of the MSB in `x`. The GCC builtin
 * `__builtin_clzl` counts the number of leading zeros its the binary
 * representation.
 *
 * Return value: an integer as the degree of `x` in GF(2)[X].
 */
static int deg64(uint64_t x)
{
    if (x == 0)
        return -1;
    return 63 - __builtin_clzl(x);
}

/*
 * Performs the euclidean division of `a` by `b` over GF(2)[X].
 * ! NOT OVER THE FIELD EXTENSION !
 * This function is only used as a step to compute the multiplicative inverse.
 * `modpoly` is a boolean flag to know whether to divide by the integer repr. of
 * the primitive polynomial which doesn't hold on 64 bits.
 *
 * Return value: a 64-bit unsigned integer as the quotient `q` in `a = bq + r`.
 */
static uint64_t gf2x_div64(uint64_t a, uint64_t b, int *modpoly)
{
    if (b == 0) {
        errx(1, "MathError: division by 0.\n");
        return 0;
    }
    uint64_t quo = 0;
    uint64_t rem = a;

    if (*modpoly) {
        int shift = 64 - deg64(b);
        quo ^= (1ULL << shift);
        rem ^= (b << shift);
        (*modpoly)--;
    }
    while (deg64(rem) >= deg64(b)) {
        int shift = deg64(rem) - deg64(b);
        quo ^= (1ULL << shift);
        rem ^= (b << shift);
    }
    return quo;
}

/*
 * Performs the multiplication of `a` times `b` over GF(2)[X] using Intel
 * intrinsics.
 *
 * Return value: a 64-bit unsigned integer as the result of `a` times `b`.
 */
static inline uint64_t gf2x_mul64(uint64_t a, uint64_t b)
{
    // Load a and b into low 64 bits
    __m128i va = _mm_set_epi64x(0, a);
    __m128i vb = _mm_set_epi64x(0, b);
    __m128i prod = _mm_clmulepi64_si128(va, vb, 0x00);

    return _mm_cvtsi128_si64(prod);
}


/*
 * Performs the multiplication of `a` times alpha over GF(2^64) with primitive
 * polynomial g = x^64 + x^4 + x^3 + x + 1 and where alpha is a primitive
 * element of the field.
 *
 * Return value: a 64-bit unsigned integer as the result of `a` times alpha.
 */
uint64_t gf2p64_mulgen(uint64_t a)
{
    uint64_t msb = (a >> 63) & 1;
    return (a << 1) ^ (msb * GF2P64_MODPOLY);
}

/*
 * Performs the multiplication of `a` times alpha^-1 over GF(2^64) with
 * primitive polynomial g = x^64 + x^4 + x^3 + x + 1 and where alpha^1 is the
 * inverse of a primitive element of the field.
 *
 * Return value: a 64-bit unsigned integer as the result of `a` times alpha^-1.
 */
uint64_t gf2p64_mulgeninv(uint64_t a)
{
    uint64_t lsb = a & 1;
    return (a >> 1) ^ (lsb * GF2P64_GENINV);
}

/*
 * Computes the multiplicative inverse of `x` as an element of GF(2^64) with
 * primitive polynomial g = x^64 + x^4 + x^3 + x + 1. It follows the xGCD
 * method.
 */
uint64_t gf2p64_inv(uint64_t x)
{
    if (x == 0)
        return 0;

    uint64_t t = 0;
    uint64_t newt = 1;
    uint64_t r = GF2P64_MODPOLY;
    uint64_t newr = x;
    uint64_t quo, tmp;
    int modpoly = 1;

    while (newr != 0) {
        quo = gf2x_div64(r, newr, &modpoly);

        tmp = r;
        r = newr;
        newr = tmp ^ gf2x_mul64(quo, newr);

        tmp = t;
        t = newt;
        newt = tmp ^ gf2x_mul64(quo, newt);
    }
    return t;
}

#ifdef __cplusplus
}
#endif

#endif
