#include <gf2p32.h>
#include <stdlib.h>
#include "lumora32.h"

// Round constants. Chosen as consecutive decimals of pi.
const uint32_t RC[NR * STATE_LEN] = {3141592653UL, 589793238UL, 462643383UL, 2795028841UL, 971693993UL, 751058209UL, 749445923UL, 781640628UL, 620899862UL, 803482534UL, 2117067982UL, 1480865132UL, 823066470UL, 938446095UL, 505822317UL, 2535940812UL, 848111745UL, 2841027019UL, 3852110555UL, 964462294UL, 895493038UL, 1964428810UL, 975665933UL, 446128475UL, 648233786UL, 783165271UL, 2019091456UL, 485669234UL, 603486104UL, 543266482UL, 1339360726UL, 2491412737UL, 2458700660UL, 631558817UL, 488152092UL, 962829254UL, 917153643UL, 678925903UL, 600113305UL, 3054882046UL, 652138414UL, 695194151UL, 1609433057UL, 2703657595UL, 919530921UL, 861173819UL, 3261179310UL, 511854807UL, 446237996UL, 2749567351UL, 885752724UL, 891227938UL, 1830119491UL, 2983367336UL, 2440656643UL, 860213949UL, 463952247UL, 3719070217UL, 986094370UL, 2770539217UL, 1762931767UL, 523846748UL, 1846766940UL, 513200056UL, 812714526UL, 3560827785UL, 771342757UL, 789609173UL, 637178721UL, 468440901UL, 2249534301UL, 465495853UL, 710507922UL, 796892589UL, 2354201995UL, 611212902UL, 1960864034UL, 4181598136UL, 2977477130UL, 996051870UL, 721134999UL, 999837297UL, 804995105UL, 973173281UL, 609631859UL, 502445945UL, 534690830UL, 2642522308UL, 2533446850UL, 3526193118UL, 817101000UL, 3137838752UL, 886587533UL, 2083814206UL, 1717766914UL, 730359825UL, 3490428755UL, 468731159UL, 562863882UL, 3537875937UL, 519577818UL, 577805321UL, 712268066UL, 1300192787UL, 661119590UL, 921642019UL, 893809525UL, 720106548UL, 586327886UL, 593615338UL, 1827968230UL, 3019520353UL, 1852968995UL, 773622599UL, 4138912497UL, 2177528347UL, 913151557UL, 485724245UL, 4150695950UL, 829533116UL, 861727855UL, 889075098UL, 3817546374UL, 649393192UL, 550604009UL, 2770167113UL, 900984882UL, 4012858361UL, 603563707UL, 660104710UL, 1819429555UL, 961989467UL, 678374494UL, 482553797UL, 747268471UL, 4047534646UL, 2080466842UL, 590694912UL, 933136770UL, 2898915210UL, 475216205UL, 696602405UL, 803815019UL, 3511253382UL, 430035587UL, 640247496UL, 473263914UL, 1992726042UL, 699227967UL, 823547816UL, 3600934172UL, 1641219924UL, 586315030UL, 2861829745UL, 557067498UL, 3850549458UL, 858692699UL, 569092721UL, 797509302UL, 955321165UL};

lumora32_t *lumora32_new(uint32_t *key)
{
    lumora32_t *l = malloc(sizeof(lumora32_t));
    if (l == NULL)
        return NULL;

    memcpy(l->key, key, sizeof(uint32_t) * STATE_LEN);
    memset(l->state, 0, sizeof(uint32_t) * STATE_LEN);

    return l;
}

void lumora32_free(lumora32_t *l)
{
    free(l);
}

/*
 * Sbox operation.
 *
 * m = n / 4.
 * s = M·b + a.
 * M is an (m x m) block of Id matrices in GF(2).
 * M = | 0| 0| 1| 1|
 *     | 1| 0| 0| 0|
 *     | 1| 1| 0| 0| x Id(m)
 *     | 0| 0| 1| 0|
 * b = (b0, ..., b31) is a vector of bits (LSB to MSB) of the multiplicative
 * inverse of the element to sub.
 * a is the primitive elements of the field extension.
 * s = (s0, ..., s31) the bits of the output of the sbox.
 */
void sbox(lumora32_t *l)
{
    // A quarter of n; m = n / 4.
    int m = 8;
    for (int i = 0; i < STATE_LEN; i++) {
        uint32_t sub = 0;
        l->state[i] = gf2p32_inv(l->state[i]);

        // First row of the ML block matrix is | 0| 0| I| I|.
        for (int j = 0; j < m; j++) {
            sub ^= (((l->state[i] >> (2 * m + j)) & 1) ^ \
                   ((l->state[i] >> (3 * m + j)) & 1)) << (0 * m + j);
        }

        // Second row of the ML block matrix is | I| 0| 0| 0|.
        for (int j = 0; j < m; j++) {
            sub ^= ((l->state[i] >> (0 * m + j)) & 1) << (1 * m + j);
        }

        // Third row of the ML block matrix is | I| I| 0| 0|.
        for (int j = 0; j < m; j++) {
            sub ^= (((l->state[i] >> (0 * m + j)) & 1) ^ \
                   ((l->state[i] >> (1 * m + j)) & 1)) << (2 * m + j);
        }

        // Fourth row of the ML block matrix is | 0| 0| I| 0|.
        for (int j = 0; j < m; j++) {
            sub ^= ((l->state[i] >> (2 * m + j)) & 1) << (3 * m + j);
        }

        l->state[i] = sub ^ GF2P32_GEN;
    }
}

/*
 * Inverse Sbox operation.
 *
 * m = n / 4.
 * s = M·b + a.
 * M^-1 is an (m x m) block of Id matrices in GF(2) as the inverse of M used
 * above.
 * M^-1 = | 0| 1| 0| 0|
 *        | 0| 1| 1| 0|
 *        | 0| 0| 0| 1| x Id(m)
 *        | 1| 0| 0| 1|
 * b = (b0, ..., b31) is a vector of bits (LSB to MSB) of the multiplicative
 * inverse of the element to sub.
 * a is the primitive elements of the field extension.
 * s = (s0, ..., s31) the bits of the output of the sbox.
 */
void inv_sbox(lumora32_t *l)
{
    // A quarter of n; m = n / 4.
    int m = 8;
    for (int i = 0; i < STATE_LEN; i++) {
        uint32_t sub = 0;
        l->state[i] ^= GF2P32_GEN;

        // First row of the ML^-1 block matrix is | 0| I| 0| 0|.
        for (int j = 0; j < m; j++){
            sub ^= ((l->state[i] >> (1 * m + j)) & 1) << (0 * m + j);
        }

        // Second row of the ML^-1 block matrix is | 0| I| I| 0|.
        for (int j = 0; j < m; j++){
            sub ^= (((l->state[i] >> (1 * m + j)) & 1) ^ \
                   ((l->state[i] >> (2 * m + j)) & 1)) << (1 * m + j);
        }

        // Third row of the ML^-1 block matrix is | 0| 0| 0| I|.
        for (int j = 0; j < m; j++){
            sub ^= ((l->state[i] >> (3 * m + j)) & 1) << (2 * m + j);
        }

        // Fourth row of the ML^-1 block matrix is | I| 0| 0| I|.
        for (int j = 0; j < m; j++){
            sub ^= (((l->state[i] >> (0 * m + j)) & 1) ^ \
                   ((l->state[i] >> (3 * m + j)) & 1)) << (3 * m + j);
        }

        l->state[i] = gf2p32_inv(sub);
    }
}

/*
 * MixColumn operation.
 * Sequential approach, we first compute M4 x b then M3 x (M4 x b) and so on.
 *
 * M1 x (M2 x (M3 x (M4 x b)))
 * Mi x (x0, x1, x2, x3) = (b0, b1, b2, b3)
 */
void mix_columns(lumora32_t *l)
{
    uint32_t b0, b1, b2, b3;
    int nb_mds_matrices = 4;
    for (int i = 0; i < STATE_NBCOLS; i++) {
        // Iterate through all MDS matrices M4, M3, M2, M1.
        for (int j = nb_mds_matrices; j > 0; j--) {
            switch (j) {
                case 1:
                case 4:
                    b0 = l->state[i + 8] ^ l->state[i + 12];
                    b1 = l->state[i + 0];
                    b2 = l->state[i + 0] ^ l->state[i + 4];
                    b3 = l->state[i + 8];
                    break;
                case 2:
                    b0 = l->state[i + 8] ^ gf2p32_mulgen(l->state[i + 12]);
                    b1 = l->state[i + 0];
                    b2 = l->state[i + 4] ^ gf2p32_mulgeninv(l->state[i + 0]);
                    b3 = l->state[i + 8];
                    break;
                case 3:
                    b0 = l->state[i + 8] ^ l->state[i + 12];
                    b1 = l->state[i + 0];
                    b2 = l->state[i + 4] ^ gf2p32_mulgeninv(l->state[i + 0]);
                    b3 = l->state[i + 8];
                    break;
            }
            l->state[i +  0] = b0;
            l->state[i +  4] = b1;
            l->state[i +  8] = b2;
            l->state[i + 12] = b3;
        }
    }
}

/*
 * Inverse MixColumn operation.
 * Sequential approach, we first compute M1^-1 x b then M2^-1 x (M1^-1 x b) and
 * so on.
 *
 * M4^-1 x (M3^-1 x (M2^-1 x (M1^-1 x b)))
 * Mi x (x0, x1, x2, x3) = (b0, b1, b2, b3)
 */
void inv_mix_columns(lumora32_t *l)
{
    uint32_t b0, b1, b2, b3;
    int nb_mds_matrices = 4;
    for (int i = 0; i < STATE_NBCOLS; i++) {
        // Iterate through all MDS matrices M1, M2, M3, M4.
        for (int j = 1; j <= nb_mds_matrices; j++) {
            switch (j) {
                case 1:
                case 4:
                    b0 = l->state[i + 4];
                    b1 = l->state[i + 4] ^ l->state[i + 8];
                    b2 = l->state[i + 12];
                    b3 = l->state[i + 0] ^ l->state[i + 12];
                    break;
                case 2:
                    b0 = l->state[i + 4];
                    b1 = l->state[i + 8] ^ gf2p32_mulgeninv(l->state[i + 4]);
                    b2 = l->state[i + 12];
                    b3 = gf2p32_mulgeninv(l->state[i +  0]) ^ \
                         gf2p32_mulgeninv(l->state[i + 12]);
                    break;
                case 3:
                    b0 = l->state[i + 4];
                    b1 = l->state[i + 8] ^ gf2p32_mulgeninv(l->state[i + 4]);
                    b2 = l->state[i + 12];
                    b3 = l->state[i + 0] ^ l->state[i + 12];
                    break;
            }
            l->state[i +  0] = b0;
            l->state[i +  4] = b1;
            l->state[i +  8] = b2;
            l->state[i + 12] = b3;
        }
    }
}

void shift_rows(lumora32_t *l)
{
    uint32_t tmp;
    // Row 0 is not shifted.

    /*
     * Shift row 1 one column to the right.
     * 4 | 5 | 6 | 7    becomes
     * 7 | 4 | 5 | 6
     */
    tmp = l->state[7];
    l->state[7] = l->state[6];
    l->state[6] = l->state[5];
    l->state[5] = l->state[4];
    l->state[4] = tmp;

    /*
     * Shift row 2 two columns to the right.
     *  8 |  9 | 10 | 11    becomes
     * 10 | 11 |  8 | 9
     */
    tmp = l->state[10];
    l->state[10] = l->state[8];
    l->state[8] = tmp;
    tmp = l->state[11];
    l->state[11] = l->state[9];
    l->state[9] = tmp;

    /*
     * Shift row 3 three column to the right.
     * 12 | 13 | 14 | 15    becomes
     * 13 | 14 | 15 | 12
     */
    tmp = l->state[12];
    l->state[12] = l->state[13];
    l->state[13] = l->state[14];
    l->state[14] = l->state[15];
    l->state[15] = tmp;
}

void inv_shift_rows(lumora32_t *l)
{
    uint32_t tmp;
    // Row 0 is not shifted.

    /*
     * Shift row 1 one column to the left.
     * 4 | 5 | 6 | 7    becomes
     * 5 | 6 | 7 | 4
     */
    tmp = l->state[4];
    l->state[4] = l->state[5];
    l->state[5] = l->state[6];
    l->state[6] = l->state[7];
    l->state[7] = tmp;

    /*
     * Shift row 2 two columns to the right.
     *  8 |  9 | 10 | 11    becomes
     * 10 | 11 |  8 | 9
     */
    tmp = l->state[10];
    l->state[10] = l->state[8];
    l->state[8] = tmp;
    tmp = l->state[11];
    l->state[11] = l->state[9];
    l->state[9] = tmp;

    /*
     * Shift row 3 three column to the left.
     * 12 | 13 | 14 | 15    becomes
     * 15 | 12 | 13 | 14
     */
    tmp = l->state[15];
    l->state[15] = l->state[14];
    l->state[14] = l->state[13];
    l->state[13] = l->state[12];
    l->state[12] = tmp;
}

/*
 * Use the Lumora context `l` to encrypt `n` words of `pt` and store it into
 * previously allocated `ct`. `n` must be a multiple of STATE_LEN (16).
 */
void encrypt(uint32_t *ct, uint32_t *pt, size_t n, lumora32_t *l)
{
    if (n % STATE_LEN != 0)
        errx(1, "Data must be aligned to block size for encryption.");

    for (size_t blk = 0; blk < n; blk += STATE_LEN) {
        // State initialisation: plaintext + key.
        for (size_t i = 0; i < STATE_LEN; i++)
            l->state[i] = pt[blk + i] ^ l->key[i];

        for (int i = 0; i < NR; i++) {
            sbox(l);
            mix_columns(l);
            shift_rows(l);

            // Applying round constants. Cell-dependent.
            for (int j = 0; j < STATE_LEN; j++)
                l->state[j] ^= RC[i * STATE_LEN + j];
        }

        // Ciphertext initialisation: state + key.
        for (size_t i = 0; i < STATE_LEN; i++)
            ct[blk + i] = l->state[i] ^ l->key[i];
    }
}

/*
 * Use the Lumora context `l` to decrypt `n` words of `ct` and store it into
 * previously allocated `pt`. `n` must be a multiple of STATE_LEN (16).
 */
void decrypt(uint32_t *pt, uint32_t *ct, size_t n, lumora32_t *l)
{
    if (n % STATE_LEN != 0)
        errx(1, "Data must be aligned to block size for decryption.");

    for (size_t blk = 0; blk < n; blk += STATE_LEN) {
        // State initialisation: ciphertext+ key.
        for (size_t i = 0; i < STATE_LEN; i++)
            l->state[i] = ct[blk + i] ^ l->key[i];

        for (int i = NR; i > 0; i--) {
            // Removing round constants. Cell-dependent.
            for (int j = 0; j < STATE_LEN; j++)
                l->state[j] ^= RC[(i - 1) * STATE_LEN + j];

            inv_shift_rows(l);
            inv_mix_columns(l);
            inv_sbox(l);
        }

        // Plaintext initialisation: state + key.
        for (size_t i = 0; i < STATE_LEN; i++)
            pt[blk + i] = l->state[i] ^ l->key[i];
    }
}
