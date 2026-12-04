#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>

/*
 * Stage 3 v3: Punctured [24,12]_4 & [23,11]_4 / [25,12]_4 / [27,13]_4
 * Hermitian self-dual / self-orthogonal constructions + L1-guided Simulated Annealing
 * with sparse nullspace-combination isotropic perturbations and best_local stagnation restarts.
 */

typedef struct {
    uint32_t x;
    uint32_t z;
} f4vec_t;

static inline f4vec_t f4_mul_w(f4vec_t v) {
    f4vec_t r = { v.x ^ v.z, v.x };
    return r;
}

static inline f4vec_t f4_mul_w2(f4vec_t v) {
    f4vec_t r = { v.z, v.x ^ v.z };
    return r;
}

static inline int f4_mul_c(int a, int b) {
    static const int lut[4][4] = {
        {0,0,0,0},
        {0,1,2,3},
        {0,2,3,1},
        {0,3,1,2}
    };
    return lut[a][b];
}

static inline int f4_conj(int a) {
    static const int lut[4] = {0, 1, 3, 2};
    return lut[a];
}

static inline int f4_get(f4vec_t v, int i) {
    int bx = (v.x >> i) & 1;
    int bz = (v.z >> i) & 1;
    if (!bx && !bz) return 0;
    if (bx && !bz) return 1;
    if (bx && bz) return 2;
    return 3;
}

static inline void f4_set(f4vec_t *v, int i, int c) {
    uint32_t m = ~(1u << i);
    v->x = (v->x & m) | ((uint32_t)(c == 1 || c == 2) << i);
    v->z = (v->z & m) | ((uint32_t)(c == 2 || c == 3) << i);
}

static inline int f4_herm_ip_nz(f4vec_t u, f4vec_t v) {
    int c0 = __builtin_parity((u.x & v.z) ^ (u.z & v.x));
    int c1 = __builtin_parity((u.x & v.x) ^ (u.z & (v.x ^ v.z)));
    return c0 | c1;
}

static __int128 K21[22][22];
static __int128 K23[24][24];
static __int128 K25[26][26];
static __int128 K27[28][28];

static void init_krawtchouk(int n, __int128 K[28][28]) {
    __int128 binom[28][28];
    memset(binom, 0, sizeof(binom));
    for (int i = 0; i <= n; i++) {
        binom[i][0] = 1;
        for (int j = 1; j <= i; j++) {
            binom[i][j] = binom[i-1][j-1] + binom[i-1][j];
        }
    }
    __int128 pow3[28];
    pow3[0] = 1;
    for (int i = 1; i <= n; i++) pow3[i] = pow3[i-1] * 3;

    for (int w = 0; w <= n; w++) {
        for (int j = 0; j <= n; j++) {
            __int128 s = 0;
            for (int r = 0; r <= w; r++) {
                if (r <= j && (w - r) <= (n - j)) {
                    __int128 term = binom[n - j][w - r] * pow3[w - r] * binom[j][r];
                    if (r & 1) s -= term;
                    else s += term;
                }
            }
            K[w][j] = s;
        }
    }
}

static void init_all_krawtchouk(void) {
    __int128 tmp[28][28];
    init_krawtchouk(21, tmp);
    for (int w = 0; w <= 21; w++)
        for (int j = 0; j <= 21; j++)
            K21[w][j] = tmp[w][j];

    init_krawtchouk(23, tmp);
    for (int w = 0; w <= 23; w++)
        for (int j = 0; j <= 23; j++)
            K23[w][j] = tmp[w][j];

    init_krawtchouk(25, tmp);
    for (int w = 0; w <= 25; w++)
        for (int j = 0; j <= 25; j++)
            K25[w][j] = tmp[w][j];

    init_krawtchouk(27, K27);
}

static void compute_weight_enum(const f4vec_t *basis, int k, uint32_t *cnt, int n) {
    uint32_t gx[28], gz[28];
    for (int i = 0; i < k; i++) {
        gx[2*i] = basis[i].x;
        gz[2*i] = basis[i].z;
        f4vec_t wv = f4_mul_w(basis[i]);
        gx[2*i + 1] = wv.x;
        gz[2*i + 1] = wv.z;
    }

    uint32_t c0[32] = {0}, c1[32] = {0}, c2[32] = {0}, c3[32] = {0};
    c0[0] = 1;

    uint32_t total = 1u << (2 * k);
    uint32_t cx = 0, cz = 0;
    uint32_t gx0 = gx[0], gz0 = gz[0];
    uint32_t gx1 = gx[1], gz1 = gz[1];
    uint32_t gx2 = gx[2], gz2 = gz[2];

    for (uint32_t m = 0; m < total; m += 8) {
        if (m > 0) {
            int b = __builtin_ctz(m);
            cx ^= gx[b];
            cz ^= gz[b];
            c0[__builtin_popcount(cx | cz)]++;
        }
        cx ^= gx0; cz ^= gz0; c1[__builtin_popcount(cx | cz)]++;
        cx ^= gx1; cz ^= gz1; c2[__builtin_popcount(cx | cz)]++;
        cx ^= gx0; cz ^= gz0; c3[__builtin_popcount(cx | cz)]++;
        cx ^= gx2; cz ^= gz2; c0[__builtin_popcount(cx | cz)]++;
        cx ^= gx0; cz ^= gz0; c1[__builtin_popcount(cx | cz)]++;
        cx ^= gx1; cz ^= gz1; c2[__builtin_popcount(cx | cz)]++;
        cx ^= gx0; cz ^= gz0; c3[__builtin_popcount(cx | cz)]++;
    }

    for (int i = 0; i <= n; i++) {
        cnt[i] = c0[i] + c1[i] + c2[i] + c3[i];
    }
}

typedef struct {
    int valid;
    int a3_gt0;
    int has_root;
    int d_C;
    int d_Cperp;
    int d13_le0;
    int d17_gt0;
    double q_star;
    double d17_ratio;
    int64_t A[28];
    int64_t B[28];
    int64_t D[28];
} eval_res_t;

/* Numerical long-double Sturm-based greatest-root estimate in (0, 1) for P(t) = 3^k D(t/3).
   Exact rational/integer root-counting certification is performed in verify_repo.py and verify_certificates.py. */
static int sturm_sign_variations(int deg, long double chain[][16], int nchain, long double x) {
    int prev_sgn = 0;
    int vars = 0;
    for (int i = 0; i < nchain; i++) {
        long double val = 0.0L;
        for (int j = deg; j >= 0; j--) {
            val = val * x + chain[i][j];
        }
        int sgn = (val > 1e-18L) ? 1 : ((val < -1e-18L) ? -1 : 0);
        if (sgn != 0) {
            if (prev_sgn != 0 && sgn != prev_sgn) vars++;
            prev_sgn = sgn;
        }
    }
    return vars;
}

static int exact_greatest_root_01(const int64_t *D_odd, int k, double *q_out) {
    __int128 c[16];
    __int128 p3 = 1;
    for (int m = k; m >= 0; m--) {
        c[m] = (__int128)D_odd[2 * m + 1] * p3;
        p3 *= 3;
    }
    int deg = k;
    while (deg > 0 && c[deg] == 0) deg--;

    /* Deflate exact roots at t = 1 via synthetic division in __int128 */
    while (deg > 0) {
        __int128 sum = 0;
        for (int i = 0; i <= deg; i++) sum += c[i];
        if (sum != 0) break;
        __int128 q[16];
        __int128 rem = 0;
        for (int i = deg; i >= 1; i--) {
            __int128 val = c[i] + rem;
            q[i - 1] = val;
            rem = val;
        }
        deg--;
        for (int i = 0; i <= deg; i++) c[i] = q[i];
    }

    /* Deflate exact roots at t = 0 */
    int shift = 0;
    while (shift <= deg && c[shift] == 0) shift++;
    if (shift > 0) {
        deg -= shift;
        for (int i = 0; i <= deg; i++) c[i] = c[i + shift];
    }
    if (deg <= 0) return 0;

    long double chain[16][16];
    memset(chain, 0, sizeof(chain));
    long double max_c = 0.0L;
    for (int i = 0; i <= deg; i++) {
        chain[0][i] = (long double)c[i];
        long double a = fabsl(chain[0][i]);
        if (a > max_c) max_c = a;
    }
    if (max_c == 0.0L) return 0;
    for (int i = 0; i <= deg; i++) chain[0][i] /= max_c;

    /* Derivative */
    for (int i = 1; i <= deg; i++) chain[1][i - 1] = chain[0][i] * (long double)i;
    int degs[16];
    degs[0] = deg;
    degs[1] = deg - 1;
    long double max_d = 0.0L;
    for (int i = 0; i <= degs[1]; i++) {
        long double a = fabsl(chain[1][i]);
        if (a > max_d) max_d = a;
    }
    if (max_d > 0.0L) {
        for (int i = 0; i <= degs[1]; i++) chain[1][i] /= max_d;
    }

    int nchain = 2;
    while (degs[nchain - 1] > 0 && nchain < 16) {
        long double rem[16];
        int da = degs[nchain - 2];
        int db = degs[nchain - 1];
        for (int i = 0; i <= da; i++) rem[i] = chain[nchain - 2][i];
        for (int i = da; i >= db; i--) {
            if (fabsl(rem[i]) > 0.0L) {
                long double coef = rem[i] / chain[nchain - 1][db];
                for (int j = 0; j <= db; j++) rem[i - db + j] -= coef * chain[nchain - 1][j];
            }
        }
        int dr = db - 1;
        while (dr >= 0 && fabsl(rem[dr]) <= 1e-16L) dr--;
        if (dr < 0) break;
        long double mx = 0.0L;
        for (int i = 0; i <= dr; i++) {
            rem[i] = -rem[i];
            long double a = fabsl(rem[i]);
            if (a > mx) mx = a;
        }
        for (int i = 0; i <= dr; i++) chain[nchain][i] = rem[i] / mx;
        degs[nchain] = dr;
        nchain++;
    }

    int v0 = sturm_sign_variations(deg, chain, nchain, 0.0L);
    int v1 = sturm_sign_variations(deg, chain, nchain, 1.0L);
    if (v0 - v1 <= 0) return 0;

    long double lo = 0.0L, hi = 1.0L;
    for (int it = 0; it < 60; it++) {
        long double mid = 0.5L * (lo + hi);
        int vm = sturm_sign_variations(deg, chain, nchain, mid);
        if (vm - v1 > 0) lo = mid;
        else hi = mid;
    }
    *q_out = (double)(0.5L * (lo + hi));
    return 1;
}

static void eval_from_cnt(const uint32_t *cnt, int n, eval_res_t *res) {
    int k = (n - 1) / 2;
    __int128 scale = (__int128)1 << (2 * k);

    res->d_C = n + 1;
    for (int w = 2; w <= n; w += 2) {
        if (cnt[w] > 0) { res->d_C = w; break; }
    }

    for (int w = 0; w <= n; w++) {
        res->A[w] = 0; res->B[w] = 0; res->D[w] = 0;
    }

    for (int w = 0; w <= n; w += 2) {
        int64_t sgn = ((w / 2) & 1) ? -1 : 1;
        res->A[w] = sgn * (int64_t)cnt[w];
    }

    res->d_Cperp = n + 1;
    for (int w = 1; w <= n; w += 2) {
        __int128 s = 0;
        if (n == 21) {
            for (int j = 0; j <= 21; j += 2) {
                if (cnt[j]) s += K21[w][j] * (__int128)cnt[j];
            }
        } else if (n == 23) {
            for (int j = 0; j <= 23; j += 2) {
                if (cnt[j]) s += K23[w][j] * (__int128)cnt[j];
            }
        } else if (n == 25) {
            for (int j = 0; j <= 25; j += 2) {
                if (cnt[j]) s += K25[w][j] * (__int128)cnt[j];
            }
        } else {
            for (int j = 0; j <= 27; j += 2) {
                if (cnt[j]) s += K27[w][j] * (__int128)cnt[j];
            }
        }
        int64_t c_perp = (int64_t)(s / scale);
        if (c_perp > 0 && w < res->d_Cperp) res->d_Cperp = w;
        int64_t sgn;
        if ((n & 3) == 3) sgn = (((w + 1) / 2) & 1) ? -1 : 1;
        else              sgn = (((w - 1) / 2) & 1) ? -1 : 1;
        res->B[w] = sgn * c_perp;
        res->D[w] = res->B[w] - 3 * res->A[w - 1];
    }

    __int128 a3 = 0, v3 = 0, v9 = 0, v7 = 0, a7 = 0;
    __int128 p3 = 1, p9 = 1, p7 = 1;
    for (int m = k; m >= 0; m--) {
        int w = 2 * m + 1;
        a3 += (__int128)res->A[2 * m] * p3;
        v3 += (__int128)res->D[w] * p3;
        v9 += (__int128)res->D[w] * p9;
        v7 += (__int128)res->D[w] * p7;
        a7 += (__int128)res->A[2 * m] * p7;
        p3 *= 3; p9 *= 9; p7 *= 7;
    }

    res->a3_gt0 = (a3 > 0);
    res->valid = (a3 > 0 && v3 == 0);
    res->d13_le0 = (v9 <= 0);
    res->d17_gt0 = (v7 > 0);
    res->d17_ratio = (a7 != 0) ? ((double)v7 / (double)a7) : -1e9;

    double q_root = 1.0;
    res->has_root = exact_greatest_root_01(res->D, k, &q_root);
    res->q_star = res->has_root ? q_root : 1.0;
}

static int f2_rank_f4basis(const f4vec_t *basis, int k) {
    uint64_t piv[64];
    int npiv = 0;
    uint64_t vecs[28];
    for (int i = 0; i < k; i++) {
        vecs[2*i] = (uint64_t)basis[i].x | ((uint64_t)basis[i].z << 32);
        f4vec_t wv = f4_mul_w(basis[i]);
        vecs[2*i + 1] = (uint64_t)wv.x | ((uint64_t)wv.z << 32);
    }
    for (int i = 0; i < 2 * k; i++) {
        uint64_t x = vecs[i];
        for (int p = 0; p < npiv; p++) {
            uint64_t pv = piv[p];
            int msb = 63 - __builtin_clzll(pv);
            if ((x >> msb) & 1ULL) x ^= pv;
        }
        if (x) {
            piv[npiv++] = x;
            for (int j = npiv - 1; j > 0; j--) {
                int m1 = 63 - __builtin_clzll(piv[j]);
                int m0 = 63 - __builtin_clzll(piv[j-1]);
                if (m1 > m0) {
                    uint64_t t = piv[j]; piv[j] = piv[j-1]; piv[j-1] = t;
                } else break;
            }
        }
    }
    return npiv;
}

static int is_herm_self_orth(const f4vec_t *basis, int k) {
    for (int i = 0; i < k; i++) {
        for (int j = i; j < k; j++) {
            if (f4_herm_ip_nz(basis[i], basis[j])) return 0;
        }
    }
    return 1;
}

static double best_q_global = 3.0 / 7.0;
static int total_hits_global = 0;

static void record_candidate(const char *tag, int n, const f4vec_t *basis, int k, const eval_res_t *res) {
    if (!res->valid || !res->d13_le0) return;
    int is_hit = res->d17_gt0;
    int is_improve = 0;
    #pragma omp critical
    {
        if (res->q_star < best_q_global - 1e-9) {
            best_q_global = res->q_star;
            is_improve = 1;
        }
        if (is_hit) total_hits_global++;
        if (is_hit || is_improve) {
            printf("[HIT n=%d %s] q_*=%.9f (rec=0.428571429) d_C=%d d_Cp=%d D17_gt0=%d\n",
                   n, tag, res->q_star, res->d_C, res->d_Cperp, is_hit);
            fflush(stdout);
            FILE *fp = fopen("stage3_hits.jsonl", "a");
            if (fp) {
                fprintf(fp, "{\"tag\":\"%s\",\"n\":%d,\"q_star\":%.12f,\"d_C\":%d,\"d_Cperp\":%d,\"d17_gt0\":%d,\"basis\":[",
                        tag, n, res->q_star, res->d_C, res->d_Cperp, is_hit);
                for (int i = 0; i < k; i++) {
                    fprintf(fp, "[%u,%u]%s", basis[i].x, basis[i].z, (i + 1 < k) ? "," : "");
                }
                fprintf(fp, "]}\n");
                fclose(fp);
            }
        }
    }
}

/* Puncture an N-qubit [N, K]_4 self-dual code at coordinate p_col -> [N-1, K-1]_4 self-orthogonal code */
static int puncture_f4(const f4vec_t *dual_basis, int K, int N, int p_col, f4vec_t *out_basis) {
    (void)N;
    f4vec_t rows[14];
    memcpy(rows, dual_basis, sizeof(f4vec_t) * K);

    int piv = -1;
    for (int i = 0; i < K; i++) {
        if (f4_get(rows[i], p_col) != 0) { piv = i; break; }
    }
    if (piv < 0) return 0;

    int pv = f4_get(rows[piv], p_col);
    f4vec_t piv_row = rows[piv];
    int m = 0;
    for (int i = 0; i < K; i++) {
        if (i == piv) continue;
        int cv = f4_get(rows[i], p_col);
        f4vec_t r = rows[i];
        if (cv != 0) {
            int inv_pv = (pv == 1) ? 1 : (pv == 2 ? 3 : 2);
            int scale = f4_mul_c(cv, inv_pv);
            f4vec_t sr = piv_row;
            if (scale == 2) sr = f4_mul_w(sr);
            else if (scale == 3) sr = f4_mul_w2(sr);
            r.x ^= sr.x;
            r.z ^= sr.z;
        }
        uint32_t low_mask = (1u << p_col) - 1u;
        uint32_t high_mask = ~((1u << (p_col + 1)) - 1u);
        out_basis[m].x = (r.x & low_mask) | ((r.x & high_mask) >> 1);
        out_basis[m].z = (r.z & low_mask) | ((r.z & high_mask) >> 1);
        m++;
    }
    return m;
}

/* Four-circulant [24, 12]_4 Hermitian self-dual codes */
static uint32_t circ6_gram(uint32_t ax, uint32_t az, int lambda) {
    int a[6], ad[6];
    for (int i = 0; i < 6; i++) {
        int bx = (ax >> i) & 1, bz = (az >> i) & 1;
        a[i] = (!bx && !bz) ? 0 : (bx && !bz ? 1 : (bx && bz ? 2 : 3));
    }
    int conj_l = f4_conj(lambda);
    ad[0] = f4_conj(a[0]);
    for (int j = 1; j < 6; j++) ad[j] = f4_mul_c(conj_l, f4_conj(a[6 - j]));

    int res[6] = {0};
    for (int i = 0; i < 6; i++) {
        if (!a[i]) continue;
        for (int j = 0; j < 6; j++) {
            if (!ad[j]) continue;
            int prod = f4_mul_c(a[i], ad[j]);
            int idx = i + j;
            if (idx >= 6) {
                idx -= 6;
                prod = f4_mul_c(prod, lambda);
            }
            res[idx] ^= prod;
        }
    }
    uint32_t packed = 0;
    for (int i = 0; i < 6; i++) packed |= ((uint32_t)res[i] << (2 * i));
    return packed;
}

static void build_four_circ_24(uint32_t ax, uint32_t az, uint32_t bx, uint32_t bz, int lambda, f4vec_t *basis24) {
    int a[6], b[6], ad[6], bd[6];
    for (int i = 0; i < 6; i++) {
        int x1 = (ax >> i) & 1, z1 = (az >> i) & 1;
        a[i] = (!x1 && !z1) ? 0 : (x1 && !z1 ? 1 : (x1 && z1 ? 2 : 3));
        int x2 = (bx >> i) & 1, z2 = (bz >> i) & 1;
        b[i] = (!x2 && !z2) ? 0 : (x2 && !z2 ? 1 : (x2 && z2 ? 2 : 3));
    }
    int conj_l = f4_conj(lambda);
    ad[0] = f4_conj(a[0]); bd[0] = f4_conj(b[0]);
    for (int j = 1; j < 6; j++) {
        ad[j] = f4_mul_c(conj_l, f4_conj(a[6 - j]));
        bd[j] = f4_mul_c(conj_l, f4_conj(b[6 - j]));
    }
    for (int r = 0; r < 6; r++) {
        f4vec_t row_top = {0, 0}, row_bot = {0, 0};
        f4_set(&row_top, r, 1);
        f4_set(&row_bot, 6 + r, 1);
        for (int c = 0; c < 6; c++) {
            int idx = c - r;
            int s_a = a[(idx + 6) % 6], s_b = b[(idx + 6) % 6];
            int s_ad = ad[(idx + 6) % 6], s_bd = bd[(idx + 6) % 6];
            if (idx < 0) {
                s_a = f4_mul_c(s_a, lambda);
                s_b = f4_mul_c(s_b, lambda);
                s_ad = f4_mul_c(s_ad, lambda);
                s_bd = f4_mul_c(s_bd, lambda);
            }
            f4_set(&row_top, 12 + c, s_a);
            f4_set(&row_top, 18 + c, s_b);
            f4_set(&row_bot, 12 + c, s_bd);
            f4_set(&row_bot, 18 + c, s_ad);
        }
        basis24[r] = row_top;
        basis24[6 + r] = row_bot;
    }
}

static int has_low_weight_b24(const f4vec_t *b24) {
    f4vec_t s[12][3];
    for (int i = 0; i < 12; i++) {
        s[i][0] = b24[i];
        s[i][1] = f4_mul_w(b24[i]);
        s[i][2] = f4_mul_w2(b24[i]);
        if (__builtin_popcount(b24[i].x | b24[i].z) <= 2) return 1;
    }
    for (int i = 0; i < 12; i++) {
        for (int j = i + 1; j < 12; j++) {
            for (int c2 = 0; c2 < 3; c2++) {
                uint32_t x2 = b24[i].x ^ s[j][c2].x;
                uint32_t z2 = b24[i].z ^ s[j][c2].z;
                if (__builtin_popcount(x2 | z2) <= 2) return 1;
                for (int l = j + 1; l < 12; l++) {
                    for (int c3 = 0; c3 < 3; c3++) {
                        uint32_t x3 = x2 ^ s[l][c3].x;
                        uint32_t z3 = z2 ^ s[l][c3].z;
                        if (__builtin_popcount(x3 | z3) <= 2) return 1;
                    }
                }
            }
        }
    }
    return 0;
}

static void sweep_four_circulant_24(f4vec_t *best23_out, double *best_e23_out, double *best_q23_out) {
    printf("=== Sweeping Four-Circulant [24, 12]_4 -> Punctured [23, 11]_4 (uncapped, cols {0,6,12,18}, wt<=2 pre-filter) ===\n");
    fflush(stdout);
    int checked = 0;
    int prefiltered = 0;
    uint32_t *grams = (uint32_t *)malloc(sizeof(uint32_t) * 4096);
    uint16_t *canon = (uint16_t *)malloc(sizeof(uint16_t) * 4096);

    for (uint32_t idx = 0; idx < 4096; idx++) {
        uint32_t ax = idx & 63u, az = (idx >> 6) & 63u;
        uint32_t w1 = (ax ^ az) | (ax << 6);
        uint32_t w2 = az | ((ax ^ az) << 6);
        uint32_t c = idx;
        if (w1 < c) c = w1;
        if (w2 < c) c = w2;
        canon[idx] = (uint16_t)c;
    }

    /* lambda=3 is F4-conjugate of lambda=2, preserving all weights and {0,6,12,18} */
    for (int lambda = 1; lambda <= 2; lambda++) {
        for (uint32_t idx = 0; idx < 4096; idx++) {
            uint32_t ax = idx & 63u, az = (idx >> 6) & 63u;
            grams[idx] = circ6_gram(ax, az, lambda);
        }
        #pragma omp parallel for schedule(dynamic, 16) reduction(+:checked,prefiltered)
        for (uint32_t ia = 0; ia < 4096; ia++) {
            if (canon[ia] != ia) continue;
            uint32_t target = grams[ia] ^ 1u; /* I_6 has 1 at pos 0 */
            for (uint32_t ib = 0; ib < 4096; ib++) {
                if (grams[ib] != target) continue;
                if (canon[ib] < ia || (canon[ib] == ia && ib < ia)) continue;
                f4vec_t b24[12], b23[11];
                build_four_circ_24(ia & 63u, (ia >> 6) & 63u, ib & 63u, (ib >> 6) & 63u, lambda, b24);
                if (!is_herm_self_orth(b24, 12)) continue;
                if (has_low_weight_b24(b24)) {
                    prefiltered++;
                    continue;
                }
                int cols[4] = {0, 6, 12, 18};
                for (int ci = 0; ci < 4; ci++) {
                    puncture_f4(b24, 12, 24, cols[ci], b23);
                    uint32_t cnt[28];
                    eval_res_t res;
                    compute_weight_enum(b23, 11, cnt, 23);
                    eval_from_cnt(cnt, 23, &res);
                    checked++;
                    char tag[64];
                    snprintf(tag, sizeof(tag), "4circ24_L%d_c%d", lambda, cols[ci]);
                    record_candidate(tag, 23, b23, 11, &res);
                    if (res.valid && res.d13_le0 && res.has_root && res.d_Cperp >= 3 && res.q_star < *best_q23_out) {
                        #pragma omp critical
                        {
                            if (res.q_star < *best_q23_out) {
                                *best_q23_out = res.q_star;
                                printf("[4circ24 best_q23] %s q_*=%.12f d_C=%d d_Cp=%d\n",
                                       tag, res.q_star, res.d_C, res.d_Cperp);
                                if (res.q_star <= 0.430) {
                                    printf("[4circ24 q<=0.430] %s q_*=%.12f d_C=%d d_Cp=%d C_w=[",
                                           tag, res.q_star, res.d_C, res.d_Cperp);
                                    for (int w = 0; w <= 22; w += 2) {
                                        printf("%sC%d=%u", (w > 0 ? " " : ""), w, cnt[w]);
                                    }
                                    printf("]\n");
                                    *best_e23_out = res.q_star;
                                    memcpy(best23_out, b23, sizeof(f4vec_t) * 11);
                                }
                                fflush(stdout);
                            }
                        }
                    }
                    if (res.d_Cperp >= 3 && res.d_C >= 4) {
                        double e = (res.valid && res.d13_le0 && res.has_root && res.q_star < 0.99) ? res.q_star : 1.0 - 0.25 * res.d17_ratio;
                        #pragma omp critical
                        {
                            if (e < *best_e23_out) {
                                *best_e23_out = e;
                                memcpy(best23_out, b23, sizeof(f4vec_t) * 11);
                            }
                        }
                    }
                }
            }
        }
        printf("Four-circulant [24,12]->[23,11] lambda=%d done: prefiltered=%d, checked=%d, best_q23=%.9f, best_e23=%.6f\n",
               lambda, prefiltered, checked, *best_q23_out, *best_e23_out);
        fflush(stdout);
    }
    FILE *sfp = fopen("best23_seed.txt", "w");
    if (sfp) {
        for (int i = 0; i < 11; i++) {
            fprintf(sfp, "%u %u\n", best23_out[i].x, best23_out[i].z);
        }
        fclose(sfp);
    }
    free(grams);
    free(canon);
}

static inline uint64_t rng_next(uint64_t *s) {
    uint64_t x = *s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    *s = x;
    return x;
}

static int build_orth_complement_nullspace(const f4vec_t *partial, int m, int n, uint64_t *null_vecs) {
    uint64_t eqs[28];
    int neq = 0;
    for (int i = 0; i < m; i++) {
        uint64_t bx = partial[i].x, bz = partial[i].z;
        eqs[neq++] = bz | (bx << 32);
        eqs[neq++] = (bx ^ bz) | (bz << 32);
    }

    uint64_t piv[28];
    int piv_col[28], npiv = 0;
    for (int i = 0; i < neq; i++) {
        uint64_t r = eqs[i];
        for (int p = 0; p < npiv; p++) {
            if ((r >> piv_col[p]) & 1ULL) r ^= piv[p];
        }
        if (r) {
            int c = 63 - __builtin_clzll(r);
            for (int p = 0; p < npiv; p++) {
                if ((piv[p] >> c) & 1ULL) piv[p] ^= r;
            }
            piv[npiv] = r; piv_col[npiv] = c; npiv++;
        }
    }

    int is_piv[64];
    memset(is_piv, 0, sizeof(is_piv));
    for (int p = 0; p < npiv; p++) is_piv[piv_col[p]] = 1;

    int nnull = 0;
    for (int c = 0; c < n; c++) {
        if (!is_piv[c]) {
            uint64_t v = 1ULL << c;
            for (int p = 0; p < npiv; p++) if ((piv[p] >> c) & 1ULL) v |= (1ULL << piv_col[p]);
            null_vecs[nnull++] = v;
        }
        int c2 = 32 + c;
        if (!is_piv[c2]) {
            uint64_t v = 1ULL << c2;
            for (int p = 0; p < npiv; p++) if ((piv[p] >> c2) & 1ULL) v |= (1ULL << piv_col[p]);
            null_vecs[nnull++] = v;
        }
    }
    return nnull;
}

static int sample_isotropic_from_partial(const f4vec_t *partial, int m, int n, uint64_t *rng, f4vec_t *out_vec) {
    uint64_t null_vecs[64];
    int nnull = build_orth_complement_nullspace(partial, m, n, null_vecs);

    uint32_t mask_n = (1u << n) - 1u;
    for (int tries = 0; tries < 64; tries++) {
        uint64_t rbits = rng_next(rng);
        uint64_t v = 0;
        for (int j = 0; j < nnull; j++) {
            if ((rbits >> (j & 63)) & 1ULL) v ^= null_vecs[j];
            if ((j & 63) == 63) rbits = rng_next(rng);
        }
        uint32_t vx = (uint32_t)(v & mask_n), vz = (uint32_t)((v >> 32) & mask_n);
        if (vx == 0 && vz == 0) continue;
        if (__builtin_popcount(vx | vz) & 1) continue;
        out_vec->x = vx; out_vec->z = vz;
        return 1;
    }
    return 0;
}

static int sample_isotropic_neighbor(const f4vec_t *basis, int k, int n, int idx, uint64_t *rng, f4vec_t *out_vec) {
    f4vec_t partial[13];
    int m = 0;
    for (int i = 0; i < k; i++) if (i != idx) partial[m++] = basis[i];
    return sample_isotropic_from_partial(partial, m, n, rng, out_vec);
}

/*
 * Heuristically pick the lowest-weight even-weight vector found among 1-term, 2-term,
 * and 64 random 3-term XOR combinations of a nullspace basis of cur^\perp.
 * Note: no strict weight bound is enforced.
 */
static int sample_sparse_nullspace_combo_perturbation(const f4vec_t *cur, int k, int n, uint64_t *rng, f4vec_t *out_vec) {
    uint64_t null_vecs[64];
    int nnull = build_orth_complement_nullspace(cur, k, n, null_vecs);
    uint32_t mask_n = (1u << n) - 1u;

    f4vec_t cands[32];
    int ncands = 0;
    int min_wt = n + 1;

    /* Search single null_vecs, all pairs, and random 3-sums for minimum even-weight vectors */
    for (int i = 0; i < nnull; i++) {
        uint64_t v = null_vecs[i];
        uint32_t vx = (uint32_t)(v & mask_n), vz = (uint32_t)((v >> 32) & mask_n);
        int wt = __builtin_popcount(vx | vz);
        if (wt > 0 && !(wt & 1)) {
            if (wt < min_wt) {
                min_wt = wt;
                ncands = 0;
                cands[ncands++] = (f4vec_t){vx, vz};
            } else if (wt == min_wt && ncands < 32) {
                cands[ncands++] = (f4vec_t){vx, vz};
            }
        }
        for (int j = i + 1; j < nnull; j++) {
            uint64_t v2 = v ^ null_vecs[j];
            uint32_t vx2 = (uint32_t)(v2 & mask_n), vz2 = (uint32_t)((v2 >> 32) & mask_n);
            int wt2 = __builtin_popcount(vx2 | vz2);
            if (wt2 > 0 && !(wt2 & 1)) {
                if (wt2 < min_wt) {
                    min_wt = wt2;
                    ncands = 0;
                    cands[ncands++] = (f4vec_t){vx2, vz2};
                } else if (wt2 == min_wt && ncands < 32) {
                    cands[ncands++] = (f4vec_t){vx2, vz2};
                }
            }
        }
    }

    for (int t = 0; t < 64 && nnull >= 3; t++) {
        int i = (int)(rng_next(rng) % nnull);
        int j = (int)(rng_next(rng) % nnull);
        int l = (int)(rng_next(rng) % nnull);
        uint64_t v = null_vecs[i] ^ null_vecs[j] ^ null_vecs[l];
        uint32_t vx = (uint32_t)(v & mask_n), vz = (uint32_t)((v >> 32) & mask_n);
        int wt = __builtin_popcount(vx | vz);
        if (wt > 0 && !(wt & 1)) {
            if (wt < min_wt) {
                min_wt = wt;
                ncands = 0;
                cands[ncands++] = (f4vec_t){vx, vz};
            } else if (wt == min_wt && ncands < 32) {
                cands[ncands++] = (f4vec_t){vx, vz};
            }
        }
    }

    if (ncands == 0) return 0;
    *out_vec = cands[rng_next(rng) % ncands];
    return 1;
}

static void random_isotropic_subspace(int n, uint64_t *rng, f4vec_t *basis) {
    int k = (n - 1) / 2;
    for (int i = 0; i < k; i++) {
        while (1) {
            f4vec_t v;
            if (!sample_isotropic_from_partial(basis, i, n, rng, &v)) continue;
            basis[i] = v;
            if (f2_rank_f4basis(basis, i + 1) == 2 * (i + 1)) break;
        }
    }
}

/* Canonical GF(2) RREF hash of the 2k-dimensional F2 symplectic span of basis[0..k-1] */
static uint64_t canonical_span_hash(const f4vec_t *basis, int k) {
    uint64_t piv[28];
    int piv_col[28];
    int npiv = 0;
    uint64_t vecs[28];
    for (int i = 0; i < k; i++) {
        vecs[2*i] = (uint64_t)basis[i].x | ((uint64_t)basis[i].z << 32);
        f4vec_t wv = f4_mul_w(basis[i]);
        vecs[2*i + 1] = (uint64_t)wv.x | ((uint64_t)wv.z << 32);
    }
    for (int i = 0; i < 2 * k; i++) {
        uint64_t r = vecs[i];
        for (int p = 0; p < npiv; p++) {
            if ((r >> piv_col[p]) & 1ULL) r ^= piv[p];
        }
        if (r) {
            int c = 63 - __builtin_clzll(r);
            for (int p = 0; p < npiv; p++) {
                if ((piv[p] >> c) & 1ULL) piv[p] ^= r;
            }
            piv[npiv] = r;
            piv_col[npiv] = c;
            npiv++;
        }
    }
    /* Insertion-sort pivot rows by piv_col descending for canonical order */
    for (int i = 1; i < npiv; i++) {
        uint64_t pr = piv[i];
        int pc = piv_col[i];
        int j = i - 1;
        while (j >= 0 && piv_col[j] < pc) {
            piv[j + 1] = piv[j];
            piv_col[j + 1] = piv_col[j];
            j--;
        }
        piv[j + 1] = pr;
        piv_col[j + 1] = pc;
    }
    uint64_t h = 14695981039346656037ULL ^ (uint64_t)npiv;
    for (int i = 0; i < npiv; i++) {
        uint64_t x = piv[i];
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        x ^= (x >> 31);
        h ^= x;
        h *= 1099511628211ULL;
    }
    return h ? h : 1ULL;
}

typedef struct {
    uint64_t *keys;
    size_t cap;
    size_t count;
} span_set_t;

static void span_set_init(span_set_t *s, size_t cap_pow2) {
    s->cap = cap_pow2;
    s->count = 0;
    s->keys = (uint64_t *)calloc(cap_pow2, sizeof(uint64_t));
}

static void span_set_free(span_set_t *s) {
    free(s->keys);
    s->keys = NULL;
}

static int span_set_insert(span_set_t *s, uint64_t h) {
    if ((s->count + 1) * 2 >= s->cap) {
        size_t new_cap = s->cap * 2;
        uint64_t *nk = (uint64_t *)calloc(new_cap, sizeof(uint64_t));
        if (!nk) return 0;
        size_t mask = new_cap - 1;
        for (size_t i = 0; i < s->cap; i++) {
            uint64_t k = s->keys[i];
            if (k) {
                size_t idx = (size_t)k & mask;
                while (nk[idx]) idx = (idx + 1) & mask;
                nk[idx] = k;
            }
        }
        free(s->keys);
        s->keys = nk;
        s->cap = new_cap;
    }
    size_t mask = s->cap - 1;
    size_t idx = (size_t)h & mask;
    while (s->keys[idx]) {
        if (s->keys[idx] == h) return 0;
        idx = (idx + 1) & mask;
    }
    s->keys[idx] = h;
    s->count++;
    return 1;
}

/* Energy function: penalize c[2] and d_Cperp < 3 (no c[4] penalty), minimize q_* directly */
static inline double calc_energy_l1(int n, const eval_res_t *r, const uint32_t *c) {
    (void)n;
    double e = 2.0 * (double)c[2];
    if (r->d_Cperp < 3) e += 3.0;
    if (r->valid && r->d13_le0 && r->has_root && r->q_star < 0.99) {
        e += r->q_star;
    } else {
        e += 1.0 - 0.25 * r->d17_ratio;
    }
    return e;
}

static void run_sa(int n, const f4vec_t *seed_basis, double duration_sec, uint64_t max_steps, uint64_t base_seed, int tid) {
    int k = (n - 1) / 2;
    uint64_t rng = base_seed ^ ((uint64_t)tid * 0xbf58476d1ce4e5b9ULL) ^ 0x9e3779b97f4a7c15ULL;
    f4vec_t cur[13], best_local[13];
    memcpy(cur, seed_basis, sizeof(f4vec_t) * k);
    memcpy(best_local, seed_basis, sizeof(f4vec_t) * k);

    span_set_t spans;
    span_set_init(&spans, 1 << 16);
    span_set_insert(&spans, canonical_span_hash(cur, k));

    uint32_t cnt[28];
    eval_res_t res;
    compute_weight_enum(cur, k, cnt, n);
    eval_from_cnt(cnt, n, &res);

    double cur_e = calc_energy_l1(n, &res, cnt);
    double best_e = cur_e;
    double best_q = (res.valid && res.d13_le0 && res.has_root && res.d_Cperp >= 3) ? res.q_star : 1.0;

    double t_start = omp_get_wtime();
    uint64_t evals = 0;
    uint64_t stag_steps = 0;
    uint64_t stag_limit = (n == 27) ? 300ULL : 2000ULL;

    while (max_steps > 0 ? (evals < max_steps) : (omp_get_wtime() - t_start < duration_sec)) {
        double cycle = (max_steps > 0)
            ? fmod((double)evals / (double)max_steps * 4.5, 1.0)
            : fmod(omp_get_wtime() - t_start, 40.0) / 40.0;
        double temp = 0.05 * pow(0.002, cycle);

        int idx = (int)(rng_next(&rng) % k);
        f4vec_t trial[13];
        memcpy(trial, cur, sizeof(f4vec_t) * k);

        /* 50% sparse nullspace-combination perturbation from cur^\perp, 50% full-row resample */
        if (rng_next(&rng) & 1ULL) {
            f4vec_t pert;
            if (!sample_sparse_nullspace_combo_perturbation(cur, k, n, &rng, &pert)) continue;
            trial[idx].x ^= pert.x;
            trial[idx].z ^= pert.z;
        } else {
            f4vec_t cand_vec;
            if (!sample_isotropic_neighbor(cur, k, n, idx, &rng, &cand_vec)) continue;
            trial[idx] = cand_vec;
        }
        if (f2_rank_f4basis(trial, k) != 2 * k) continue;

        span_set_insert(&spans, canonical_span_hash(trial, k));
        compute_weight_enum(trial, k, cnt, n);
        eval_from_cnt(cnt, n, &res);
        evals++;
        stag_steps++;

        char tag[64];
        snprintf(tag, sizeof(tag), "saL1_n%d_t%d", n, tid);
        record_candidate(tag, n, trial, k, &res);

        if (res.valid && res.d13_le0 && res.has_root && res.d_Cperp >= 3 && res.q_star < best_q) {
            best_q = res.q_star;
        }

        double new_e = calc_energy_l1(n, &res, cnt);
        double de = new_e - cur_e;
        double u = (double)(rng_next(&rng) >> 11) / (double)(1ULL << 53);
        if (de <= 0.0 || u < exp(-de / temp)) {
            memcpy(cur, trial, sizeof(f4vec_t) * k);
            cur_e = new_e;
            if (new_e < best_e - 1e-12) {
                best_e = new_e;
                memcpy(best_local, trial, sizeof(f4vec_t) * k);
                stag_steps = 0;
            }
        }

        /* Restart from best_local on stagnation instead of discarding it */
        if (stag_steps >= stag_limit) {
            memcpy(cur, best_local, sizeof(f4vec_t) * k);
            cur_e = best_e;
            stag_steps = 0;
        }
    }
    #pragma omp critical
    {
        printf("[SA-L1 tid=%d n=%d] evals=%llu distinct_spans=%zu best_q=%.9f best_e=%.6f\n",
               tid, n, (unsigned long long)evals, spans.count, best_q, best_e);
        fflush(stdout);
    }
    span_set_free(&spans);
}

typedef struct {
    char tag[64];
    int n;
    int k;
    f4vec_t basis[13];
} stdin_item_t;

static void run_stdin_batch(void) {
    stdin_item_t *items = (stdin_item_t *)malloc(sizeof(stdin_item_t) * 1024);
    int total_eval = 0, d6_21 = 0, d6_23 = 0, d4_25 = 0, d6_27 = 0;
    double best_q21 = 1.0, best_q23 = 1.0, best_q25 = 1.0, best_q27 = 1.0;
    span_set_t spans;
    span_set_init(&spans, 1 << 14);

    while (1) {
        int count = 0;
        while (count < 1024) {
            char line[1024];
            if (!fgets(line, sizeof(line), stdin)) break;
            if (line[0] == '\n' || line[0] == '#') continue;
            stdin_item_t *it = &items[count];
            char *p = line;
            int off = 0;
            if (sscanf(p, "%63s %d%n", it->tag, &it->n, &off) != 2) continue;
            p += off;
            it->k = (it->n - 1) / 2;
            if (it->k > 13) continue;
            int ok = 1;
            for (int i = 0; i < it->k; i++) {
                if (sscanf(p, "%u %u%n", &it->basis[i].x, &it->basis[i].z, &off) != 2) {
                    ok = 0; break;
                }
                p += off;
            }
            if (ok) count++;
        }
        if (count == 0) break;

        #pragma omp parallel for schedule(dynamic, 4) num_threads(2)
        for (int idx = 0; idx < count; idx++) {
            stdin_item_t *it = &items[idx];
            if (!is_herm_self_orth(it->basis, it->k)) continue;
            if (f2_rank_f4basis(it->basis, it->k) != 2 * it->k) continue;
            uint32_t cnt[28];
            eval_res_t res;
            compute_weight_enum(it->basis, it->k, cnt, it->n);
            eval_from_cnt(cnt, it->n, &res);
            record_candidate(it->tag, it->n, it->basis, it->k, &res);
            uint64_t sh = canonical_span_hash(it->basis, it->k);

            #pragma omp critical
            {
                total_eval++;
                span_set_insert(&spans, sh);
                int has_valid_thresh = (res.valid && res.d13_le0 && res.has_root && res.d_Cperp >= 3);
                if (it->n == 21) {
                    if (res.d_C >= 6 && res.d_Cperp >= 3 && has_valid_thresh) {
                        d6_21++;
                        printf("[n=21 d_C>=6 %s] C6=%u C8=%u C10=%u d_Cp=%d q_*=%.9f\n",
                               it->tag, cnt[6], cnt[8], cnt[10], res.d_Cperp, res.q_star);
                        fflush(stdout);
                    }
                    if (has_valid_thresh && res.q_star < best_q21) best_q21 = res.q_star;
                } else if (it->n == 23) {
                    if (res.d_C >= 6 && res.d_Cperp >= 3 && has_valid_thresh) {
                        d6_23++;
                        printf("[n=23 d_C>=6 %s] C6=%u C8=%u C10=%u d_Cp=%d q_*=%.9f\n",
                               it->tag, cnt[6], cnt[8], cnt[10], res.d_Cperp, res.q_star);
                        fflush(stdout);
                    }
                    if (has_valid_thresh && res.q_star < best_q23) best_q23 = res.q_star;
                } else if (it->n == 25) {
                    if (cnt[2] == 0 && cnt[4] <= 45 && res.d_Cperp >= 3 && has_valid_thresh) {
                        d4_25++;
                        printf("[n=25 C2=0,C4<=45 %s] C4=%u C6=%u C8=%u d_Cp=%d q_*=%.9f\n",
                               it->tag, cnt[4], cnt[6], cnt[8], res.d_Cperp, res.q_star);
                        fflush(stdout);
                    }
                    if (has_valid_thresh && res.q_star < best_q25) best_q25 = res.q_star;
                } else if (it->n == 27) {
                    if (res.d_C >= 6 && res.d_Cperp >= 3 && has_valid_thresh) {
                        d6_27++;
                        printf("[n=27 d_C>=6 %s] C6=%u C8=%u C10=%u d_Cp=%d q_*=%.9f\n",
                               it->tag, cnt[6], cnt[8], cnt[10], res.d_Cperp, res.q_star);
                        fflush(stdout);
                    }
                    if (has_valid_thresh && res.q_star < best_q27) best_q27 = res.q_star;
                }
            }
        }
    }
    size_t n_distinct = spans.count;
    span_set_free(&spans);
    free(items);
    printf("Batch done: evaluated=%d, distinct_spans=%zu, n21(d_C>=6,valid)=%d best_q21=%.9f, n23(d_C>=6,valid)=%d best_q23=%.9f, n25(C2=0,C4<=45,valid)=%d best_q25=%.9f, n27(d_C>=6,valid)=%d best_q27=%.9f, hits=%d\n",
           total_eval, n_distinct, d6_21, best_q21, d6_23, best_q23, d4_25, best_q25, d6_27, best_q27, total_hits_global);
    fflush(stdout);
}

static void build_bk25_basis(f4vec_t *b25) {
    static const int r0[5] = {1, 3, 3, 1, 0};
    static const int r1[5] = {0, 1, 3, 3, 1};
    memset(b25, 0, sizeof(f4vec_t) * 12);
    for (int b = 0; b < 5; b++) {
        for (int i = 0; i < 5; i++) {
            f4_set(&b25[2*b],     5*b + i, r0[i]);
            f4_set(&b25[2*b + 1], 5*b + i, r1[i]);
        }
    }
    for (int b = 0; b < 5; b++) {
        for (int i = 0; i < 5; i++) {
            f4_set(&b25[10], 5*b + i, r0[b]);
            f4_set(&b25[11], 5*b + i, r1[b]);
        }
    }
}

int main(int argc, char **argv) {
    init_all_krawtchouk();
    if (argc > 1 && strcmp(argv[1], "--stdin") == 0) {
        run_stdin_batch();
        return 0;
    }
    double duration = 240.0;
    uint64_t max_steps = 0;
    uint64_t base_seed = 20260401ULL;
    int target_n = 0;
    int skip_4circ = 0;
    int seed_from_23 = 0;
    int seed_bk = 0;
    int pos_arg = 0;
    for (int a = 1; a < argc; a++) {
        if (strcmp(argv[a], "--skip-4circ") == 0) {
            skip_4circ = 1;
        } else if (strcmp(argv[a], "--seed-from-23") == 0) {
            seed_from_23 = 1;
        } else if (strcmp(argv[a], "--seed-bk") == 0) {
            seed_bk = 1;
        } else if (strcmp(argv[a], "--seed") == 0 && a + 1 < argc) {
            base_seed = strtoull(argv[++a], NULL, 10);
        } else if (strcmp(argv[a], "--steps") == 0 && a + 1 < argc) {
            max_steps = strtoull(argv[++a], NULL, 10);
        } else if (pos_arg == 0) {
            duration = atof(argv[a]);
            pos_arg++;
        } else if (pos_arg == 1) {
            target_n = atoi(argv[a]);
            pos_arg++;
        }
    }

    f4vec_t best23[13], best25[13], best27[13];
    double best_e23 = 1e9, best_e25 = 1e9, best_e27 = 1e9;
    double best_q23 = 1.0, best_q25 = 1.0, best_q27 = 1.0;
    uint64_t seed_rng = 0x5555555555555555ULL ^ base_seed;
    random_isotropic_subspace(23, &seed_rng, best23);
    random_isotropic_subspace(25, &seed_rng, best25);
    random_isotropic_subspace(27, &seed_rng, best27);

    if (target_n == 0 || target_n == 23) {
        if (!skip_4circ) {
            /* 1. Four-circulant [24, 12]_4 -> Punctured [23, 11]_4 */
            sweep_four_circulant_24(best23, &best_e23, &best_q23);
        } else {
            FILE *sfp = fopen("best23_seed.txt", "r");
            if (sfp) {
                f4vec_t tmp23[13];
                int ok = 1;
                for (int i = 0; i < 11; i++) {
                    if (fscanf(sfp, "%u %u", &tmp23[i].x, &tmp23[i].z) != 2) { ok = 0; break; }
                }
                fclose(sfp);
                if (ok && is_herm_self_orth(tmp23, 11) && f2_rank_f4basis(tmp23, 11) == 22) {
                    memcpy(best23, tmp23, sizeof(f4vec_t) * 11);
                    printf("Loaded best23 seed from best23_seed.txt\n");
                    fflush(stdout);
                }
            }
        }
    }

    int seeded_25 = 0, seeded_27 = 0;
    if (seed_bk) {
        build_bk25_basis(best25);
        if (!is_herm_self_orth(best25, 12) || f2_rank_f4basis(best25, 12) != 24) {
            fprintf(stderr, "ASSERT FAILED: BK25 basis not Hermitian self-orthogonal rank 24\n");
            return 1;
        }
        uint32_t cnt[28]; eval_res_t res;
        compute_weight_enum(best25, 12, cnt, 25);
        eval_from_cnt(cnt, 25, &res);
        if (res.d_C != 4 || res.d_Cperp != 9 || fabs(res.q_star - 3.0 / 7.0) > 1e-7) {
            fprintf(stderr, "ASSERT FAILED: BK25 d_C=%d d_Cp=%d q_*=%.12f\n",
                    res.d_C, res.d_Cperp, res.q_star);
            return 1;
        }
        best_e25 = calc_energy_l1(25, &res, cnt);
        best_q25 = res.q_star;
        seeded_25 = 1;
        printf("Seeded n=25 with exact [[25,1,9]] BK code: d_C=%d d_Cp=%d q_*=%.12f energy=%.6f\n",
               res.d_C, res.d_Cperp, res.q_star, best_e25);
        fflush(stdout);

        /* For n=27, extend [[25,1,9]] with X_25 X_26 (no 13th-row extension of [[25,1,9]] can have both d_C>=4 and d_Cp>=3) */
        memcpy(best27, best25, sizeof(f4vec_t) * 12);
        best27[12] = (f4vec_t){ (1u << 25) | (1u << 26), 0u };
        if (is_herm_self_orth(best27, 13) && f2_rank_f4basis(best27, 13) == 26) {
            compute_weight_enum(best27, 13, cnt, 27);
            eval_from_cnt(cnt, 27, &res);
            best_e27 = calc_energy_l1(27, &res, cnt);
            best_q27 = (res.valid && res.d13_le0 && res.d_Cperp >= 3) ? res.q_star : 1.0;
            seeded_27 = 1;
            printf("Seeded n=27 from [[25,1,9]] + X25X26: d_C=%d d_Cp=%d q_*=%.12f energy=%.6f\n",
                   res.d_C, res.d_Cperp, res.q_star, best_e27);
            fflush(stdout);
        }
    }
    if (seed_from_23) {
        FILE *sfp = fopen("best23_seed.txt", "r");
        if (sfp) {
            f4vec_t tmp23[13];
            int ok = 1;
            for (int i = 0; i < 11; i++) {
                if (fscanf(sfp, "%u %u", &tmp23[i].x, &tmp23[i].z) != 2) { ok = 0; break; }
            }
            fclose(sfp);
            if (ok && is_herm_self_orth(tmp23, 11) && f2_rank_f4basis(tmp23, 11) == 22) {
                memcpy(best23, tmp23, sizeof(f4vec_t) * 11);
                /* Pad to k=12 (n=25) with disjoint weight-2 X_23 X_24 */
                memcpy(best25, tmp23, sizeof(f4vec_t) * 11);
                best25[11] = (f4vec_t){ (1u << 23) | (1u << 24), 0u };
                if (is_herm_self_orth(best25, 12) && f2_rank_f4basis(best25, 12) == 24) {
                    uint32_t cnt[28]; eval_res_t res;
                    compute_weight_enum(best25, 12, cnt, 25);
                    eval_from_cnt(cnt, 25, &res);
                    best_e25 = calc_energy_l1(25, &res, cnt);
                    best_q25 = (res.valid && res.d13_le0 && res.d_Cperp >= 3) ? res.q_star : 1.0;
                    seeded_25 = 1;
                    printf("Seeded n=25 from best23_seed.txt + X23X24: q_*=%.9f energy=%.6f d_C=%d d_Cp=%d\n",
                           res.q_star, best_e25, res.d_C, res.d_Cperp);
                    fflush(stdout);
                }
                /* Pad to k=13 (n=27) with disjoint weight-2 X_23 X_24 and X_25 X_26 */
                memcpy(best27, best25, sizeof(f4vec_t) * 12);
                best27[12] = (f4vec_t){ (1u << 25) | (1u << 26), 0u };
                if (is_herm_self_orth(best27, 13) && f2_rank_f4basis(best27, 13) == 26) {
                    uint32_t cnt[28]; eval_res_t res;
                    compute_weight_enum(best27, 13, cnt, 27);
                    eval_from_cnt(cnt, 27, &res);
                    best_e27 = calc_energy_l1(27, &res, cnt);
                    best_q27 = (res.valid && res.d13_le0 && res.d_Cperp >= 3) ? res.q_star : 1.0;
                    seeded_27 = 1;
                    printf("Seeded n=27 from best23_seed.txt + X23X24,X25X26: q_*=%.9f energy=%.6f d_C=%d d_Cp=%d\n",
                           res.q_star, best_e27, res.d_C, res.d_Cperp);
                    fflush(stdout);
                }
            }
        }
    }

    if ((target_n == 0 || target_n == 25) && !seeded_25) {
        /* 2. Sample 200 random non-binary isotropic [25, 12]_4 seeds */
        printf("=== Sampling 200 random isotropic [25, 12]_4 seeds ===\n");
        fflush(stdout);
        uint32_t cnt[28];
        eval_res_t res;
        for (int s = 0; s < 200; s++) {
            f4vec_t tmp[13];
            random_isotropic_subspace(25, &seed_rng, tmp);
            compute_weight_enum(tmp, 12, cnt, 25);
            eval_from_cnt(cnt, 25, &res);
            record_candidate("rand25", 25, tmp, 12, &res);
            if (res.valid && res.d13_le0 && res.d_Cperp >= 3 && res.q_star < best_q25) best_q25 = res.q_star;
            double e = calc_energy_l1(25, &res, cnt);
            if (e < best_e25) {
                best_e25 = e;
                memcpy(best25, tmp, sizeof(f4vec_t) * 12);
            }
        }
        printf("Best random n=25 seed: best_q25=%.9f energy=%.6f\n", best_q25, best_e25);
        fflush(stdout);
    }

    if (target_n == 27 && !seeded_27) {
        /* 3. Sample 50 random non-binary isotropic [27, 13]_4 seeds */
        printf("=== Sampling 50 random isotropic [27, 13]_4 seeds ===\n");
        fflush(stdout);
        uint32_t cnt[28];
        eval_res_t res;
        for (int s = 0; s < 50; s++) {
            f4vec_t tmp[13];
            random_isotropic_subspace(27, &seed_rng, tmp);
            compute_weight_enum(tmp, 13, cnt, 27);
            eval_from_cnt(cnt, 27, &res);
            record_candidate("rand27", 27, tmp, 13, &res);
            if (res.valid && res.d13_le0 && res.d_Cperp >= 3 && res.q_star < best_q27) best_q27 = res.q_star;
            double e = calc_energy_l1(27, &res, cnt);
            if (e < best_e27) {
                best_e27 = e;
                memcpy(best27, tmp, sizeof(f4vec_t) * 13);
            }
        }
        printf("Best random n=27 seed: best_q27=%.9f energy=%.6f\n", best_q27, best_e27);
        fflush(stdout);
    }

    /* 4. OpenMP L1-guided SA across both cores */
    printf("=== Starting OpenMP L1-guided SA (seed=%llu, max_steps=%llu, duration=%.1fs) across 2 threads ===\n",
           (unsigned long long)base_seed, (unsigned long long)max_steps, duration);
    fflush(stdout);

    #pragma omp parallel num_threads(2)
    {
        int tid = omp_get_thread_num();
        if (target_n == 23)      run_sa(23, best23, duration, max_steps, base_seed, tid);
        else if (target_n == 25) run_sa(25, best25, duration, max_steps, base_seed, tid);
        else if (target_n == 27) run_sa(27, best27, duration, max_steps, base_seed, tid);
        else {
            if (tid == 0) run_sa(23, best23, duration, max_steps, base_seed, tid);
            else          run_sa(25, best25, duration, max_steps, base_seed, tid);
        }
    }

    printf("Done! Total D(1/sqrt(7))>0 hits: %d, best_q_global=%.9f\n",
           total_hits_global, best_q_global);
    return 0;
}
