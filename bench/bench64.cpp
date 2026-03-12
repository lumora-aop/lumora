#define ANKERL_NANOBENCH_IMPLEMENT

#include <sys/time.h>
#include "lumora64.h"
#include "nanobench.h"

int main() {
    /* Seed the PRNG with current time in us. */
    struct timeval tv;
    gettimeofday(&tv, NULL);
    srand((time_t)tv.tv_usec);

    /* Set random state. */
    lumora64_t *l = (lumora64_t *)malloc(sizeof(lumora64_t));
    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint64_t)rand() << 32) ^ (uint64_t)rand();

    ankerl::nanobench::Bench().run("[Lumora64] Sbox", [&] {
        sbox(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora64] Mix Columns", [&] {
        mix_columns(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora64] Shift Rows", [&] {
        shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    /* ---------------------------------------------------------------------- */

    ankerl::nanobench::Bench().run("[Lumora64] Inv Sbox", [&] {
        sbox(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora64] Inv Mix Columns", [&] {
        inv_mix_columns(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora64] Inv Shift Rows", [&] {
        inv_shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    /* ---------------------------------------------------------------------- */

    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint64_t)rand() << 32) ^ (uint64_t)rand();

    ankerl::nanobench::Bench().run("[Lumora64] Round (1 blk)", [&] {
        sbox(l);
        mix_columns(l);
        shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });


    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint64_t)rand() << 32) ^ (uint64_t)rand();

    ankerl::nanobench::Bench().run("[Lumora64] Inv Round (1 blk)", [&] {
        inv_shift_rows(l);
        inv_mix_columns(l);
        inv_sbox(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    /* ---------------------------------------------------------------------- */

    uint64_t key[STATE_LEN];
    for (size_t i = 0; i < STATE_LEN; i++)
        key[i] = ((uint64_t)rand() << 32) ^ (uint64_t)rand();
    l = lumora64_new(key);
    uint64_t plaintext[16];
    for (size_t i = 0; i < 16; i++)
        plaintext[i] = ((uint64_t)rand() << 32) ^ (uint64_t)rand();

    uint64_t ciphertext[16];
    ankerl::nanobench::Bench().run("[Lumora64] EM Encryption", [&] {
        encrypt(ciphertext, plaintext, 16, l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora64] EM Decryption", [&] {
        decrypt(plaintext, ciphertext, 16, l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });
}
