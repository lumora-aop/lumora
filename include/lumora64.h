#ifndef LUMORA64_H
#define LUMORA64_H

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
#define NR 8

// Context for a Lumora cipher.
typedef struct
{
    // Secret key.
    uint64_t key[STATE_LEN];
    // Lumora internal state: a 4x4 array.
    uint64_t state[STATE_LEN];
} lumora64_t;

/* Memory management. */
lumora64_t *lumora64_new(uint64_t *key);
void lumora64_free(lumora64_t *l);

/* Primitives. */
void sbox(lumora64_t *l);
void mix_columns(lumora64_t *l);
void shift_rows(lumora64_t *l);

void inv_sbox(lumora64_t *l);
void inv_mix_columns(lumora64_t *l);
void inv_shift_rows(lumora64_t *l);

/* Generic operations. */
void encrypt(uint64_t *ct, uint64_t *pt, size_t n, lumora64_t *l);
void decrypt(uint64_t *pt, uint64_t *ct, size_t n, lumora64_t *l);

#ifdef __cplusplus
}
#endif

#endif
