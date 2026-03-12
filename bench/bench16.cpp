#define ANKERL_NANOBENCH_IMPLEMENT

#include <sys/time.h>
#include "lumora16.h"
#include "nanobench.h"

int main() {
    /* Seed the PRNG with current time in us. */
    struct timeval tv;
    gettimeofday(&tv, NULL);
    srand((time_t)tv.tv_usec);

    /* Set random state. */
    lumora16_t *l = (lumora16_t *)malloc(sizeof(lumora16_t));
    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint16_t)rand() << 8) ^ (uint16_t)rand();

    ankerl::nanobench::Bench().run("[Lumora16] Sbox", [&] {
        sbox(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora16] Sbox LUT", [&] {
        sbox_lut(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora16] Mix Columns", [&] {
        mix_columns(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora16] Shift Rows", [&] {
        shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    /* ---------------------------------------------------------------------- */

    ankerl::nanobench::Bench().run("[Lumora16] Inv Sbox", [&] {
        inv_sbox(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora16] Inv Sbox LUT", [&] {
        inv_sbox_lut(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora16] Inv Mix Columns", [&] {
        inv_mix_columns(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora16] Inv Shift Rows", [&] {
        inv_shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    /* ---------------------------------------------------------------------- */

    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint16_t)rand() << 8) ^ (uint16_t)rand();

    ankerl::nanobench::Bench().run("[Lumora16] Round (1 blk)", [&] {
        sbox(l);
        mix_columns(l);
        shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint16_t)rand() << 8) ^ (uint16_t)rand();

    ankerl::nanobench::Bench().run("[Lumora16] Round (1 blk; LUT)", [&] {
        sbox_lut(l);
        mix_columns(l);
        shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });


    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint16_t)rand() << 8) ^ (uint16_t)rand();

    ankerl::nanobench::Bench().run("[Lumora16] Inv Round (1 blk)", [&] {
        inv_shift_rows(l);
        inv_mix_columns(l);
        inv_sbox(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    for (size_t i = 0; i < STATE_LEN; i++)
        l->state[i] = ((uint16_t)rand() << 8) ^ (uint16_t)rand();

    ankerl::nanobench::Bench().run("[Lumora16] Inv Round (1 blk; LUT)", [&] {
        inv_sbox_lut(l);
        inv_mix_columns(l);
        inv_shift_rows(l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });


    /* ---------------------------------------------------------------------- */

    uint16_t key[STATE_LEN];
    for (size_t i = 0; i < STATE_LEN; i++)
        key[i] = ((uint16_t)rand() << 8) ^ (uint16_t)rand();
    l = lumora16_new(key);
    uint16_t plaintext[16];
    for (size_t i = 0; i < 16; i++)
        plaintext[i] = ((uint16_t)rand() << 8) ^ (uint16_t)rand();

    uint16_t ciphertext[16];
    ankerl::nanobench::Bench().run("[Lumora16] EM Encryption", [&] {
        encrypt(ciphertext, plaintext, 16, l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });

    ankerl::nanobench::Bench().run("[Lumora16] EM Decryption", [&] {
        decrypt(plaintext, ciphertext, 16, l);
        ankerl::nanobench::doNotOptimizeAway(l);
    });
}
