#include <gf2p64.h>
#include <stdlib.h>
#include "lumora64.h"

// Round constants. Chosen as consecutive decimals of pi.
const uint64_t RC[NR * STATE_LEN] = {3141592653589793238ULL, 4626433832795028841ULL, 9716939937510582097ULL, 4944592307816406286ULL, 2089986280348253421ULL, 17067982148086513282ULL, 3066470938446095505ULL, 8223172535940812848ULL, 11174502841027019385ULL, 2110555964462294895ULL, 4930381964428810975ULL, 6659334461284756482ULL, 3378678316527120190ULL, 9145648566923460348ULL, 6104543266482133936ULL, 7260249141273724587ULL, 6606315588174881520ULL, 9209628292540917153ULL, 6436789259036001133ULL, 5305488204665213841ULL, 4695194151160943305ULL, 7270365759591953092ULL, 1861173819326117931ULL, 5118548074462379962ULL, 7495673518857527248ULL, 9122793818301194912ULL, 9833673362440656643ULL, 8602139494639522473ULL, 7190702179860943702ULL, 7705392171762931767ULL, 5238467481846766940ULL, 5132000568127145263ULL, 5608277857713427577ULL, 8960917363717872146ULL, 8440901224953430146ULL, 5495853710507922796ULL, 8925892354201995611ULL, 2129021960864034418ULL, 15981362977477130996ULL, 5187072113499999983ULL, 7297804995105973173ULL, 2816096318595024459ULL, 4553469083026425223ULL, 8253344685035261931ULL, 1881710100031378387ULL, 5288658753320838142ULL, 6171776691473035982ULL, 5349042875546873115ULL, 9562863882353787593ULL, 7519577818577805321ULL, 7122680661300192787ULL, 6611195909216420198ULL, 9380952572010654858ULL, 6327886593615338182ULL, 7968230301952035301ULL, 8529689957736225994ULL, 13891249721775283479ULL, 13151557485724245415ULL, 6959508295331168617ULL, 2785588907509838175ULL, 4637464939319255060ULL, 4009277016711390098ULL, 4882401285836160356ULL, 3707660104710181942ULL, 9555961989467678374ULL, 4944825537977472684ULL, 7104047534646208046ULL, 6842590694912933136ULL, 7702898915210475216ULL, 2056966024058038150ULL, 1935112533824300355ULL, 8764024749647326391ULL, 4199272604269922796ULL, 7823547816360093417ULL, 2164121992458631503ULL, 2861829745557067498ULL, 3850549458858692699ULL, 5690927210797509302ULL, 9553211653449872027ULL, 5596023648066549911ULL, 9881834797753566369ULL, 8074265425278625518ULL, 18417574672890977772ULL, 7938000816470600161ULL, 4524919217321721477ULL, 2350141441973568548ULL, 16136115735255213347ULL, 5741849468438523323ULL, 9073941433345477624ULL, 16862518983569485562ULL, 9921922218427255025ULL, 4256887671790494601ULL, 6534668049886272327ULL, 9178608578438382796ULL, 7976681454100953883ULL, 7863609506800642251ULL, 2520511739298489608ULL, 4128488626945604241ULL, 9652850222106611863ULL, 6744278622039194945ULL, 4712371378696095636ULL, 4371917287467764657ULL, 5739624138908658326ULL, 4599581339047802759ULL, 9946576407895126946ULL, 8398352595709825822ULL, 6205224894077267194ULL, 7826848260147699090ULL, 2640136394437455305ULL, 6820349625245174939ULL, 9651431429809190659ULL, 2509372216964615157ULL, 9858387410597885959ULL, 7729754989301617539ULL, 2846813826868386894ULL, 2774155991855925245ULL, 9539594310499725246ULL, 8084598727364469584ULL, 8653836736222626099ULL, 12460805124388439045ULL, 12441365497627807977ULL, 15691435997700129616ULL, 8944169486855584840ULL, 6353422072225828488ULL, 6481584560285060168ULL, 4273945226746767889ULL, 5252138522549954666ULL, 7278239864565961163ULL};

lumora64_t *lumora64_new(uint64_t *key)
{
    lumora64_t *l = malloc(sizeof(lumora64_t));
    if (l == NULL)
        return NULL;

    memcpy(l->key, key, sizeof(uint64_t) * STATE_LEN);
    memset(l->state, 0, sizeof(uint64_t) * STATE_LEN);

    return l;
}

void lumora64_free(lumora64_t *l)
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
 * b = (b0, ..., b63) is a vector of bits (LSB to MSB) of the multiplicative
 * inverse of the element to sub.
 * a is the primitive elements of the field extension.
 * s = (s0, ..., s63) the bits of the output of the sbox.
 */
void sbox(lumora64_t *l)
{
    // A quarter of n; m = n / 4.
    int m = 16;
    for (int i = 0; i < STATE_LEN; i++) {
        uint64_t sub = 0;
        l->state[i] = gf2p64_inv(l->state[i]);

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

        l->state[i] = sub ^ GF2P64_GEN;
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
 * b = (b0, ..., b63) is a vector of bits (LSB to MSB) of the multiplicative
 * inverse of the element to sub.
 * a is the primitive elements of the field extension.
 * s = (s0, ..., s63) the bits of the output of the sbox.
 */
void inv_sbox(lumora64_t *l)
{
    // A quarter of n; m = n / 4.
    int m = 16;
    for (int i = 0; i < STATE_LEN; i++) {
        uint64_t sub = 0;
        l->state[i] ^= GF2P64_GEN;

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

        l->state[i] = gf2p64_inv(sub);
    }
}

/*
 * MixColumn operation.
 * Sequential approach, we first compute M4 x b then M3 x (M4 x b) and so on.
 *
 * M1 x (M2 x (M3 x (M4 x b)))
 * Mi x (x0, x1, x2, x3) = (b0, b1, b2, b3)
 */
void mix_columns(lumora64_t *l)
{
    uint64_t b0, b1, b2, b3;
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
                    b0 = l->state[i + 8] ^ gf2p64_mulgen(l->state[i + 12]);
                    b1 = l->state[i + 0];
                    b2 = l->state[i + 4] ^ gf2p64_mulgeninv(l->state[i + 0]);
                    b3 = l->state[i + 8];
                    break;
                case 3:
                    b0 = l->state[i + 8] ^ l->state[i + 12];
                    b1 = l->state[i + 0];
                    b2 = l->state[i + 4] ^ gf2p64_mulgeninv(l->state[i + 0]);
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
void inv_mix_columns(lumora64_t *l)
{
    uint64_t b0, b1, b2, b3;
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
                    b1 = l->state[i + 8] ^ gf2p64_mulgeninv(l->state[i + 4]);
                    b2 = l->state[i + 12];
                    b3 = gf2p64_mulgeninv(l->state[i +  0]) ^ \
                         gf2p64_mulgeninv(l->state[i + 12]);
                    break;
                case 3:
                    b0 = l->state[i + 4];
                    b1 = l->state[i + 8] ^ gf2p64_mulgeninv(l->state[i + 4]);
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

void shift_rows(lumora64_t *l)
{
    uint64_t tmp;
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

void inv_shift_rows(lumora64_t *l)
{
    uint64_t tmp;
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
void encrypt(uint64_t *ct, uint64_t *pt, size_t n, lumora64_t *l)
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
void decrypt(uint64_t *pt, uint64_t *ct, size_t n, lumora64_t *l)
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
