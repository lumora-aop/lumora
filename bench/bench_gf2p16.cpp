#define ANKERL_NANOBENCH_IMPLEMENT

#include <sys/time.h>
#include "gf2p16.h"
#include "nanobench.h"

int main() {
    /* Seed the PRNG with current time in us. */
    struct timeval tv;
    gettimeofday(&tv, NULL);
    srand((time_t)tv.tv_usec);

    uint16_t a = ((uint16_t)rand() << 8) ^ (uint16_t)rand();

    ankerl::nanobench::Bench().run("[Lumora16] gf2p16 mul gen", [&] {
        uint16_t res = gf2p16_mulgen(a);
        ankerl::nanobench::doNotOptimizeAway(res);
    });

    ankerl::nanobench::Bench().run("[Lumora16] gf2p16 mul geninv", [&] {
        uint16_t res = gf2p16_mulgeninv(a);
        ankerl::nanobench::doNotOptimizeAway(res);
    });

    ankerl::nanobench::Bench().run("[Lumora16] gf2p16 inv", [&] {
        uint16_t res = gf2p16_inv(a);
        ankerl::nanobench::doNotOptimizeAway(res);
    });
}
