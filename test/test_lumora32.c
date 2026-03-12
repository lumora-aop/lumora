#include <stdlib.h>
#include <sys/time.h>
#include "lumora32.h"

int main(void)
{
    /* Seed the PRNG with current time in us. */
    struct timeval tv;
    gettimeofday(&tv, NULL);
    srand((time_t)tv.tv_usec);

    uint32_t key[STATE_LEN];
    for (size_t i = 0; i < STATE_LEN; i++)
        key[i] = ((uint32_t)rand() << 16) ^ (uint32_t)rand();

    lumora32_t *l = lumora32_new(key);

    size_t n = 32;
    uint32_t plaintext[32];
    uint32_t ciphertext[32];
    uint32_t dec[32];
    for (size_t i = 0; i < n; i++)
        plaintext[i] = ((uint32_t)rand() << 16) ^ (uint32_t)rand();

    encrypt(ciphertext, plaintext, n, l);
    decrypt(dec, ciphertext, n, l);

    lumora32_free(l);

    return memcmp(plaintext, dec, sizeof(uint32_t) * n);
}
