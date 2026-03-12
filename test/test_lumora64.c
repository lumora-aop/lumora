#include <stdlib.h>
#include <sys/time.h>
#include "lumora64.h"

int main(void)
{
    /* Seed the PRNG with current time in us. */
    struct timeval tv;
    gettimeofday(&tv, NULL);
    srand((time_t)tv.tv_usec);

    uint64_t key[STATE_LEN];
    for (size_t i = 0; i < STATE_LEN; i++)
        key[i] = ((uint64_t)rand() << 32) ^ (uint64_t)rand();

    lumora64_t *l = lumora64_new(key);

    size_t n = 32;
    uint64_t plaintext[32];
    uint64_t ciphertext[32];
    uint64_t dec[32];
    for (size_t i = 0; i < n; i++)
        plaintext[i] = ((uint64_t)rand() << 32) ^ (uint64_t)rand();

    encrypt(ciphertext, plaintext, n, l);
    decrypt(dec, ciphertext, n, l);

    lumora64_free(l);

    return memcmp(plaintext, dec, sizeof(uint64_t) * n);
}
