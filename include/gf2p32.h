#ifndef GF2P32_H
#define GF2P32_H

#include <err.h>
#include <immintrin.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * GF(2^32) constants for multiplication with primitive polynomial
 * `a^32 + a^22 + a^2 + a + 1` and generator `a`.
 *
 * Its modular reduction constant is
 * (1<<22) | (1<<2) | (1<<1) | (1<<0) = 0x400007.
 */
#define GF2P32_MODPOLY 0x400007UL
// Integer representation of `a`.
#define GF2P32_GEN 0x2UL
// Integer representation of `a^-1`.
#define GF2P32_GENINV 0x80200003UL


uint32_t gf2p32_mulgen(uint32_t a);
uint32_t gf2p32_mulgeninv(uint32_t a);
uint32_t gf2p32_inv(uint32_t x);

/*
 * Computes the degree of `x`, an element of GF(2)[X] seen as an 32-bit unsigned
 * integer. This consists in the offset of the MSB in `x`. The GCC builtin
 * `__builtin_clz` counts the number of leading zeros its the binary
 * representation.
 * XXX - portability.
 *
 * Return value: an integer as the degree of `x` in GF(2)[X].
 */
static int deg32(uint32_t x)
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
 * the primitive polynomial which doesn't hold on 32 bits.
 *
 * Return value: a 32-bit unsigned integer as the quotient `q` in `a = bq + r`.
 */
uint32_t gf2x_div32(uint32_t a, uint32_t b, int *modpoly)
{
    if (b == 0) {
        errx(1, "MathError: division by 0.\n");
        return 0;
    }
    uint32_t quo = 0;
    uint32_t rem = a;

    if (*modpoly) {
        int shift = 32 - deg32(b);
        quo ^= (1UL << shift);
        rem ^= (b << shift);
        (*modpoly)--;
    }
    while (deg32(rem) >= deg32(b)) {
        int shift = deg32(rem) - deg32(b);
        quo ^= (1UL << shift);
        rem ^= (b << shift);
    }
    return quo;
}

/*
 * Performs the multiplication of `a` times `b` over GF(2)[X] using Intel
 * intrinsics.
 *
 * Return value: a 32-bit unsigned integer as the result of `a` times `b`.
 */
static inline uint32_t gf2x_mul32(uint32_t a, uint32_t b)
{
    // Load a and b into low 32 bits
    __m128i va = _mm_set_epi64x(0, a);
    __m128i vb = _mm_set_epi64x(0, b);
    __m128i prod = _mm_clmulepi64_si128(va, vb, 0x00);

    return _mm_cvtsi128_si32(prod);
}

/*
 * Performs the multiplication of `a` times `b` over GF(2^32) with primitive
 * polynomial g = x^32 + x^22 + x^2 + x + 1.
 *
 * Return value: a 32-bit unsigned integer as the result of `a` times `b`.
 */
uint32_t gf2p32_mul(uint32_t a, uint32_t b)
{
    uint32_t _2p31 = 1UL << 31;
    uint32_t res = 0;
    while (b != 0) {
        if (b & 1)
            res ^= a;
        if (a & _2p31)
            a = (a << 1) ^ GF2P32_MODPOLY;
        else
            a <<= 1;
        b >>= 1;
    }
    return res;
}

/*
 * Performs the multiplication of `a` times alpha over GF(2^32) with primitive
 * polynomial g = x^32 + x^22 + x^2 + x + 1 and where alpha is a primitive
 * element of the field.
 *
 * Return value: a 32-bit unsigned integer as the result of `a` times alpha.
 */
uint32_t gf2p32_mulgen(uint32_t a)
{
    uint32_t msb = (a >> 31) & 1;
    return (a << 1) ^ (msb * GF2P32_MODPOLY);
}

/*
 * Performs the multiplication of `a` times alpha^-1 over GF(2^32) with
 * primitive polynomial g = x^32 + x^22 + x^2 + x + 1 and where alpha^1 is the
 * inverse of a primitive element of the field.
 *
 * Return value: a 32-bit unsigned integer as the result of `a` times alpha^-1.
 */
uint32_t gf2p32_mulgeninv(uint32_t a)
{
    uint32_t lsb = a & 1;
    return (a >> 1) ^ (lsb * GF2P32_GENINV);
}

/*
 * Computes the multiplicative inverse of `x` as an element of GF(2^32) with
 * primitive polynomial g = x^32 + x^22 + x^2 + x + 1. It follows the xGCD
 * method.
 */
uint32_t gf2p32_inv(uint32_t x)
{
    if (x == 0)
        return 0;

    uint32_t t = 0;
    uint32_t newt = 1;
    uint32_t r = GF2P32_MODPOLY;
    uint32_t newr = x;
    uint32_t quo, tmp;
    int modpoly = 1;

    while (newr != 0) {
        quo = gf2x_div32(r, newr, &modpoly);

        tmp = r;
        r = newr;
        newr = tmp ^ gf2x_mul32(quo, newr);

        tmp = t;
        t = newt;
        newt = tmp ^ gf2x_mul32(quo, newt);
    }
    return t;
}

#ifdef __cplusplus
}
#endif

#endif
