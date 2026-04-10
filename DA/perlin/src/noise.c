#include <math.h>
#include <stdio.h>
#include "noise.h"

#if defined(_MSC_VER)
#define inline __inline
#endif

#define lerp(t, a, b) ((a) + (t) * ((b) - (a)))

static const float GRAD3[16][3] = {
    {1,1,0},{-1,1,0},{1,-1,0},{-1,-1,0}, 
    {1,0,1},{-1,0,1},{1,0,-1},{-1,0,-1}, 
    {0,1,1},{0,-1,1},{0,1,-1},{0,-1,-1},
    {1,0,-1},{-1,0,-1},{0,-1,1},{0,1,1}
};

const unsigned char PERM[] = {
    151, 160, 137, 91, 90, 15, 131, 13, 201, 95, 96, 53, 194, 233, 7, 225, 140,
    36, 103, 30, 69, 142, 8, 99, 37, 240, 21, 10, 23, 190, 6, 148, 247, 120,
    234, 75, 0, 26, 197, 62, 94, 252, 219, 203, 117, 35, 11, 32, 57, 177, 33,
    88, 237, 149, 56, 87, 174, 20, 125, 136, 171, 168, 68, 175, 74, 165, 71,
    134, 139, 48, 27, 166, 77, 146, 158, 231, 83, 111, 229, 122, 60, 211, 133,
    230, 220, 105, 92, 41, 55, 46, 245, 40, 244, 102, 143, 54, 65, 25, 63, 161,
    1, 216, 80, 73, 209, 76, 132, 187, 208, 89, 18, 169, 200, 196, 135, 130,
    116, 188, 159, 86, 164, 100, 109, 198, 173, 186, 3, 64, 52, 217, 226, 250,
    124, 123, 5, 202, 38, 147, 118, 126, 255, 82, 85, 212, 207, 206, 59, 227,
    47, 16, 58, 17, 182, 189, 28, 42, 223, 183, 170, 213, 119, 248, 152, 2, 44,
    154, 163, 70, 221, 153, 101, 155, 167, 43, 172, 9, 129, 22, 39, 253, 19, 98,
    108, 110, 79, 113, 224, 232, 178, 185, 112, 104, 218, 246, 97, 228, 251, 34,
    242, 193, 238, 210, 144, 12, 191, 179, 162, 241, 81, 51, 145, 235, 249, 14,
    239, 107, 49, 192, 214, 31, 181, 199, 106, 157, 184, 84, 204, 176, 115, 121,
    50, 45, 127, 4, 150, 254, 138, 236, 205, 93, 222, 114, 67, 29, 24, 72, 243,
    141, 128, 195, 78, 66, 215, 61, 156, 180, 151, 160, 137, 91, 90, 15, 131,
    13, 201, 95, 96, 53, 194, 233, 7, 225, 140, 36, 103, 30, 69, 142, 8, 99, 37,
    240, 21, 10, 23, 190, 6, 148, 247, 120, 234, 75, 0, 26, 197, 62, 94, 252,
    219, 203, 117, 35, 11, 32, 57, 177, 33, 88, 237, 149, 56, 87, 174, 20, 125,
    136, 171, 168, 68, 175, 74, 165, 71, 134, 139, 48, 27, 166, 77, 146, 158,
    231, 83, 111, 229, 122, 60, 211, 133, 230, 220, 105, 92, 41, 55, 46, 245,
    40, 244, 102, 143, 54, 65, 25, 63, 161, 1, 216, 80, 73, 209, 76, 132, 187,
    208, 89, 18, 169, 200, 196, 135, 130, 116, 188, 159, 86, 164, 100, 109, 198,
    173, 186, 3, 64, 52, 217, 226, 250, 124, 123, 5, 202, 38, 147, 118, 126,
    255, 82, 85, 212, 207, 206, 59, 227, 47, 16, 58, 17, 182, 189, 28, 42, 223,
    183, 170, 213, 119, 248, 152, 2, 44, 154, 163, 70, 221, 153, 101, 155, 167,
    43, 172, 9, 129, 22, 39, 253, 19, 98, 108, 110, 79, 113, 224, 232, 178, 185,
    112, 104, 218, 246, 97, 228, 251, 34, 242, 193, 238, 210, 144, 12, 191, 179,
    162, 241, 81, 51, 145, 235, 249, 14, 239, 107, 49, 192, 214, 31, 181, 199,
    106, 157, 184, 84, 204, 176, 115, 121, 50, 45, 127, 4, 150, 254, 138, 236,
    205, 93, 222, 114, 67, 29, 24, 72, 243, 141, 128, 195, 78, 66, 215, 61, 156,
    180
};

const unsigned char SIMPLEX[][4] = {
    {0,1,2,3},{0,1,3,2},{0,0,0,0},{0,2,3,1},{0,0,0,0},{0,0,0,0},{0,0,0,0},
    {1,2,3,0},{0,2,1,3},{0,0,0,0},{0,3,1,2},{0,3,2,1},{0,0,0,0},{0,0,0,0},
    {0,0,0,0},{1,3,2,0},{0,0,0,0},{0,0,0,0},{0,0,0,0},{0,0,0,0},{0,0,0,0},
    {0,0,0,0},{0,0,0,0},{0,0,0,0},{1,2,0,3},{0,0,0,0},{1,3,0,2},{0,0,0,0},
    {0,0,0,0},{0,0,0,0},{2,3,0,1},{2,3,1,0},{1,0,2,3},{1,0,3,2},{0,0,0,0},
    {0,0,0,0},{0,0,0,0},{2,0,3,1},{0,0,0,0},{2,1,3,0},{0,0,0,0},{0,0,0,0},
    {0,0,0,0},{0,0,0,0},{0,0,0,0},{0,0,0,0},{0,0,0,0},{0,0,0,0},{2,0,1,3},
    {0,0,0,0},{0,0,0,0},{0,0,0,0},{3,0,1,2},{3,0,2,1},{0,0,0,0},{3,1,2,0}, 
    {2,1,0,3},{0,0,0,0},{0,0,0,0},{0,0,0,0},{3,1,0,2},{0,0,0,0},{3,2,0,1},
    {3,2,1,0}
};

static inline float
grad3(const int hash, const float x, const float y, const float z)
{
	const int h = hash & 15;
	return x * GRAD3[h][0] + y * GRAD3[h][1] + z * GRAD3[h][2];
}

float fast_sin(float x) {
    volatile float z = (x + 25165824.0f);
    x = x - (z - 25165824.0f);
    float y = x - x * fabsf(x);
    const float Q = 3.1f;
    const float P = 3.6f;
    return y * (Q + P * fabsf(y));
}

float fast_cos(float x) {
    return fast_sin(x + 0.5f);
}

float noise3(float x, float y, float z, const int repeatx, const int repeaty, const int repeatz, const int base) {
    float fx, fy, fz;
    int A, AA, AB, B, BA, BB;
    
    int i = (int)floorf(fmodf(x, repeatx));
    int j = (int)floorf(fmodf(y, repeaty));
    int k = (int)floorf(fmodf(z, repeatz));
    int ii = (int)fmodf(i + 1,  repeatx);
    int jj = (int)fmodf(j + 1, repeaty);
    int kk = (int)fmodf(k + 1, repeatz);

    // Debug: 打印原始索引
    //fprintf(stderr, "[C noise3] input: x=%f y=%f z=%f repeat=%d base=%d\n", x, y, z, repeatx, base);
    //fprintf(stderr, "[C noise3] raw: i=%d j=%d k=%d ii=%d jj=%d kk=%d\n", i, j, k, ii, jj, kk);

    i = (i & 255) + base; j = (j & 255) + base; k = (k & 255) + base;
    ii = (ii & 255) + base; jj = (jj & 255) + base; kk = (kk & 255) + base;

    // Debug: 打印调整后的索引
    //fprintf(stderr, "[C noise3] adj: i=%d j=%d k=%d ii=%d jj=%d kk=%d\n", i, j, k, ii, jj, kk);

    x -= floorf(x); y -= floorf(y); z -= floorf(z);
    
    fx = x*x*x * (x * (x * 6 - 15) + 10);
    fy = y*y*y * (y * (y * 6 - 15) + 10);
    fz = z*z*z * (z * (z * 6 - 15) + 10);

    // Debug: 打印小数部分和插值因子
    //fprintf(stderr, "[C noise3] frac: x=%f y=%f z=%f fx=%f fy=%f fz=%f\n", x, y, z, fx, fy, fz);

    A = PERM[i];
    AA = PERM[(A + j) & 511];
    AB = PERM[(A + jj) & 511];
    B = PERM[ii];
    BA = PERM[(B + j) & 511];
    BB = PERM[(B + jj) & 511];

    // Debug: 打印 PERM 查表结果
    //fprintf(stderr, "[C noise3] PERM: A=%d AA=%d AB=%d B=%d BA=%d BB=%d\n", A, AA, AB, B, BA, BB);
    //fflush(stderr);
        
    return lerp(fz, lerp(fy, lerp(fx, grad3(PERM[(AA + k) & 511], x, y, z),
                                      grad3(PERM[(BA + k) & 511], x - 1, y, z)),
                             lerp(fx, grad3(PERM[(AB + k) & 511], x, y - 1, z),
                                      grad3(PERM[(BB + k) & 511], x - 1, y - 1, z))),
                    lerp(fy, lerp(fx, grad3(PERM[(AA + kk) & 511], x, y, z - 1),
                                      grad3(PERM[(BA + kk) & 511], x - 1, y, z - 1)),
                             lerp(fx, grad3(PERM[(AB + kk) & 511], x, y - 1, z - 1),
                                      grad3(PERM[(BB + kk) & 511], x - 1, y - 1, z - 1))));
}


float fbm_noise3(float x, float y, float z, int octaves, float persistence, int base) {
    const float lacunarity = 2.0f;
    const int repeat = 1024;

    float freq = 1.0f;
    float amp  = 1.0f;
    float max  = 0.0f;
    float total = 0.0f;

    //Debug
	//fprintf(stderr,"[fbm_noise3] x=%f y=%f z=%f octaves=%d repeat=%d base=%d\n",x, y, z, octaves, repeat, base);
	//fflush(stderr);

    for (int i = 0; i < octaves; i++) {
        total += noise3(x * freq, y * freq, z * freq,
                        (int)(repeat * freq), (int)(repeat * freq), (int)(repeat * freq),
                        base) * amp;
        //Debug
		//fprintf(stderr,"[fbm_noise3] total=%f \n", total);
		//fflush(stderr);

        max  += amp;
        freq *= lacunarity;
        amp  *= persistence;
    }
    //Debug
    //printf("%f\n", total);
    return total / max;
}

float pnoise3_python_exact(
    float x, float y, float z,
    int octaves,
    float persistence,
    float lacunarity,
    int repeatx,
    int repeaty,
    int repeatz,
    int base
) {
    /* 和 py_noise3 完全一致 */

    //Debug
	//fprintf(stderr,"[pnoise3_python_exact] x=%f y=%f z=%f octaves=%d repeatx=%d base=%d\n",x, y, z, octaves, repeatx, base);
	//fflush(stderr);

    if (octaves <= 0) {
        /* Python 里是抛异常，这里你可以自己决定 */
        return 0.0f;
    }

    if (octaves == 1) {
        return noise3(
            x, y, z,
            repeatx, repeaty, repeatz,
            base
        );
    }

    float freq  = 1.0f;
    float amp   = 1.0f;
    float max   = 0.0f;
    float total = 0.0f;

    for (int i = 0; i < octaves; i++) {
        total += noise3(
            x * freq,
            y * freq,
            z * freq,
            (int)(repeatx * freq),
            (int)(repeaty * freq),
            (int)(repeatz * freq),
            base
        ) * amp;

        //Debug
		//fprintf(stderr,"[fbm_noise3] total=%f \n", total);
		//fflush(stderr);
        
        max  += amp;
        freq *= lacunarity;
        amp  *= persistence;
    }

    return total / max;
}
