#include <stdlib.h>
#include <sys/time.h>
#include "lumora16.h"

int main(void)
{
    /* Seed the PRNG with current time in us. */
    struct timeval tv;
    gettimeofday(&tv, NULL);
    srand((time_t)tv.tv_usec);

    uint16_t key[STATE_LEN];
    for (size_t i = 0; i < STATE_LEN; i++)
        key[i] = ((uint16_t)rand() << 8) ^ (uint16_t)rand();

    lumora16_t *l = lumora16_new(key);

    size_t n = 32;
    uint16_t plaintext[32];
    uint16_t ciphertext[32];
    uint16_t dec[32];
    for (size_t i = 0; i < n; i++)
        plaintext[i] = ((uint16_t)rand() << 8) ^ (uint16_t)rand();

    encrypt(ciphertext, plaintext, n, l);
    decrypt(dec, ciphertext, n, l);

    lumora16_free(l);

    return memcmp(plaintext, dec, sizeof(uint16_t) * n);
}

