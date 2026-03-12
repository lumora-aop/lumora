#ifndef LUMORA32_H
#define LUMORA32_H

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
#define NR 10

// Context for a Lumora cipher.
typedef struct
{
    // Secret key.
    uint32_t key[STATE_LEN];
    // Lumora internal state: a 4x4 array.
    uint32_t state[STATE_LEN];
} lumora32_t;

/* Memory management. */
lumora32_t *lumora32_new(uint32_t *key);
void lumora32_free(lumora32_t *l);

/* Primitives. */
void sbox(lumora32_t *l);
void mix_columns(lumora32_t *l);
void shift_rows(lumora32_t *l);

void inv_sbox(lumora32_t *l);
void inv_mix_columns(lumora32_t *l);
void inv_shift_rows(lumora32_t *l);

/* Generic operations. */
void encrypt(uint32_t *ct, uint32_t *pt, size_t n, lumora32_t *l);
void decrypt(uint32_t *pt, uint32_t *ct, size_t n, lumora32_t *l);

#ifdef __cplusplus
}
#endif

#endif
