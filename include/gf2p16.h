#ifndef GF2P16_H
#define GF2P16_H

#include <err.h>
#include <immintrin.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * GF(2^16) constants for multiplication with primitive polynomial
 * `a^16 + a^12 + a^3 + a + 1` and generator `a`.
 *
 * Its modular reduction constant is
 * (1<<12) | (1<<3) | (1<<1) | (1<<0) = 0x100b.
 */
#define GF2P16_MODPOLY 0x100bU
// Integer representation of `a`.
#define GF2P16_GEN 0x2U
// Integer representation of `a^-1`.
#define GF2P16_GENINV 0x8805U

uint16_t gf2p16_mulgen(uint16_t a);
uint16_t gf2p16_mulgeninv(uint16_t a);
uint16_t gf2p16_inv(uint16_t x);
uint16_t gf2p16_inv_it(uint16_t a);

/*
 * Computes the degree of `x`, an element of GF(2)[X] seen as an 32-bit unsigned
 * integer. This consists in the offset of the MSB in `x`. The GCC builtin
 * `__builtin_clz` counts the number of leading zeros in its binary
 * representation.
 * XXX - We need to cast it to a 32-bit unsigned int because there is no 16-bit
 * alternative to `__builtin_clz`.
 *
 * Return value: an integer as the degree of `x` in GF(2)[X].
 */
static int deg16(uint32_t x)
{
    if (x == 0)
        return -1;
    return 31 - __builtin_clz(x);
}

/*
 * Performs the euclidean division of `a` by `b` over GF(2)[X].
 * ! NOT OVER THE FIELD EXTENSION !
 * This function is only used as a step to compute the multiplicative inverse.
 * `modpoly` is a boolean flag to know whether to divide by the integer repr. of
 * the primitive polynomial which doesn't hold on 16 bits.
 *
 * Return value: a 16-bit unsigned integer as the quotient `q` in `a = bq + r`.
 */
static uint16_t gf2x_div16(uint16_t a, uint16_t b, int *modpoly)
{
    if (b == 0) {
        errx(1, "MathError: division by 0.\n");
        return 0;
    }
    uint16_t quo = 0;
    uint16_t rem = a;

    if (*modpoly) {
        int shift = 16 - deg16(b);
        quo ^= (1U << shift);
        rem ^= (b << shift);
        (*modpoly)--;
    }
    while (deg16(rem) >= deg16(b)) {
        int shift = deg16(rem) - deg16(b);
        quo ^= (1U << shift);
        rem ^= (b << shift);
    }
    return quo;
}

/*
 * Performs the multiplication of `a` times `b` over GF(2)[X] using Intel
 * intrinsics.
 *
 * Return value: a 16-bit unsigned integer as the result of `a` times `b`.
 */
static inline uint16_t gf2x_mul16(uint16_t a, uint16_t b)
{
    // Load a and b into low 16 bits
    __m128i va = _mm_set_epi64x(0, a);
    __m128i vb = _mm_set_epi64x(0, b);
    __m128i prod = _mm_clmulepi64_si128(va, vb, 0x00);

    return (uint16_t)_mm_cvtsi128_si32(prod);
}

/*
 * Performs the multiplication of `a` times alpha over GF(2^16) with primitive
 * polynomial g = x^16 + x^12 + x^3 + x + 1 and where alpha is a primitive
 * element of the field.
 *
 * Return value: a 16-bit unsigned integer as the result of `a` times alpha.
 */
uint16_t gf2p16_mulgen(uint16_t a)
{
    uint16_t msb = (a >> 15) & 1;
    return (a << 1) ^ (msb * GF2P16_MODPOLY);
}

/*
 * Performs the multiplication of `a` times alpha^-1 over GF(2^16) with
 * primitive polynomial g = x^16 + x^12 + x^3 + x + 1 and where alpha^1 is the
 * inverse of a primitive element of the field.
 *
 * Return value: a 16-bit unsigned integer as the result of `a` times alpha^-1.
 */
uint16_t gf2p16_mulgeninv(uint16_t a)
{
    uint16_t lsb = a & 1;
    return (a >> 1) ^ (lsb * GF2P16_GENINV);
}

/*
 * Computes the multiplicative inverse of `x` as an element of GF(2^16) with
 * primitive polynomial g = x^16 + x^12 + x^3 + x + 1. It follows the xGCD
 * method.
 */
uint16_t gf2p16_inv(uint16_t x)
{
    if (x == 0)
        return 0;

    uint16_t t = 0;
    uint16_t newt = 1;
    uint16_t r = GF2P16_MODPOLY;
    uint16_t newr = x;
    uint16_t quo, tmp;
    int modpoly = 1;

    while (newr != 0) {
        quo = gf2x_div16(r, newr, &modpoly);

        tmp = r;
        r = newr;
        newr = tmp ^ gf2x_mul16(quo, newr);

        tmp = t;
        t = newt;
        newt = tmp ^ gf2x_mul16(quo, newt);
    }
    return t;
}

#ifdef __cplusplus
}
#endif

#endif
