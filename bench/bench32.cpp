#define ANKERL_NANOBENCH_IMPLEMENT

#include <sys/time.h>
#include "lumora32.h"
#include "nanobench.h"

int main() {
    /* Seed the PRNG with current time in us. */
    struct timeval tv;
    gettimeofday(&tv, NULL);
    srand((time_t)tv.tv_usec);

    /* Set random state. */
    lumora32_t *l = (lumora32_t *)malloc(sizeof(lumora32_t));
    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint32_t)rand() << 16) ^ (uint32_t)rand();

    ankerl::nanobench::Bench().run("[Lumora32] Sbox", [&] {
        sbox(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora32] Mix Columns", [&] {
        mix_columns(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora32] Shift Rows", [&] {
        shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    /* ---------------------------------------------------------------------- */

    ankerl::nanobench::Bench().run("[Lumora32] Inv Sbox", [&] {
        inv_sbox(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora32] Inv Mix Columns", [&] {
        inv_mix_columns(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora32] Inv Shift Rows", [&] {
        inv_shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    /* ---------------------------------------------------------------------- */

    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint32_t)rand() << 16) ^ (uint32_t)rand();

    ankerl::nanobench::Bench().run("[Lumora32] Round (1 blk)", [&] {
        sbox(l);
        mix_columns(l);
        shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });


    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint32_t)rand() << 16) ^ (uint32_t)rand();

    ankerl::nanobench::Bench().run("[Lumora32] Inv Round (1 blk)", [&] {
        inv_shift_rows(l);
        inv_mix_columns(l);
        inv_sbox(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    /* ---------------------------------------------------------------------- */

    uint32_t key[STATE_LEN];
    for (size_t i = 0; i < STATE_LEN; i++)
        key[i] = ((uint32_t)rand() << 16) ^ (uint32_t)rand();
    l = lumora32_new(key);
    uint32_t plaintext[16];
    for (size_t i = 0; i < 16; i++)
        plaintext[i] = ((uint32_t)rand() << 16) ^ (uint32_t)rand();

    uint32_t ciphertext[16];
    ankerl::nanobench::Bench().run("[Lumora32] Encryption", [&] {
        encrypt(ciphertext, plaintext, 16, l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora32] Decryption", [&] {
        decrypt(plaintext, ciphertext, 16, l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });
}
