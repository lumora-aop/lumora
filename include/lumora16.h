#ifndef LUMORA16_H
#define LUMORA16_H

#include <stdint.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

// Number of elements in the state matrix.
#define STATE_LEN 16
// Number of columns in the state matrix.
#define STATE_NBCOLS 4
// Number of rounds.
#define NR 12

// Context for a Lumora cipher.
typedef struct
{
    // Secret key.
    uint16_t key[STATE_LEN];
    // Lumora internal state: a 4x4 array.
    uint16_t state[STATE_LEN];
} lumora16_t;

/* Memory management. */
lumora16_t *lumora16_new(uint16_t *key);
void lumora16_free(lumora16_t *l);

/* Primitives. */
void sbox(lumora16_t *l);
void sbox_lut(lumora16_t *l);
void mix_columns(lumora16_t *l);
void shift_rows(lumora16_t *l);

void inv_sbox(lumora16_t *l);
void inv_sbox_lut(lumora16_t *l);
void inv_mix_columns(lumora16_t *l);
void inv_shift_rows(lumora16_t *l);

/* Generic operations. */
void encrypt(uint16_t *ct, uint16_t *pt, size_t n, lumora16_t *l);
void decrypt(uint16_t *pt, uint16_t *ct, size_t n, lumora16_t *l);

#ifdef __cplusplus
}
#endif

#endif
