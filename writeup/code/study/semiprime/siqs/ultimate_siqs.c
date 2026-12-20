#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <gmp.h>
#include <omp.h>

#define TILE_SIZE 32768
#define MAX_S     12
#define LOG_SCALE 0.75
#define HT_BITS   22
#define HT_SIZE   (1 << HT_BITS)
#define HT_MASK   (HT_SIZE - 1)

/* ---------- Snelle modulaire hulpfuncties ---------- */
static inline int64_t mod_pow(int64_t a, int64_t e, int64_t m) {
    int64_t r = 1;
    a %= m; if (a < 0) a += m;
    while (e > 0) {
        if (e & 1) r = (int64_t)((__int128)r * a % m);
        a = (int64_t)((__int128)a * a % m);
        e >>= 1;
    }
    return r;
}

static inline int64_t mod_inv(int64_t a, int64_t m) {
    int64_t t = 0, nt = 1, r = m, nr = a % m;
    if (nr < 0) nr += m;
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    return (t < 0) ? t + m : t;
}

static int legendre_ui(const mpz_t a, uint32_t p) {
    uint64_t r = mpz_fdiv_ui(a, p);
    if (r == 0) return 0;
    int64_t res = mod_pow((int64_t)r, (p - 1) / 2, p);
    return (res == (int64_t)(p - 1)) ? -1 : (int)res;
}

static uint32_t tonelli_shanks(uint64_t n, uint32_t p) {
    n %= p;
    if (n == 0 || p == 2) return (uint32_t)n;
    if ((p & 3) == 3) return (uint32_t)mod_pow((int64_t)n, (p + 1) / 4, p);
    uint32_t q = p - 1, s = 0;
    while ((q & 1) == 0) { q >>= 1; s++; }
    uint32_t z = 2;
    while (mod_pow(z, (p - 1) / 2, p) != (int64_t)(p - 1)) z++;
    uint32_t m = s;
    int64_t c = mod_pow(z, q, p);
    int64_t t = mod_pow((int64_t)n, q, p);
    int64_t r = mod_pow((int64_t)n, (q + 1) / 2, p);
    while (t != 1) {
        uint32_t i = 1;
        int64_t tmp = ((__int128)t * t) % p;
        while (tmp != 1) { tmp = ((__int128)tmp * tmp) % p; i++; }
        int64_t b = mod_pow(c, 1LL << (m - i - 1), p);
        m = i;
        c = ((__int128)b * b) % p;
        t = ((__int128)t * c) % p;
        r = ((__int128)r * b) % p;
    }
    return (uint32_t)r;
}

/* ---------- Priemzeef & Knuth-Schroeppel Spectrale Multiplier ---------- */
static uint32_t *sieve_primes(uint32_t limit, uint32_t *out_cnt) {
    uint8_t *is_comp = calloc(limit + 1, 1);
    for (uint32_t p = 2; (uint64_t)p * p <= limit; p++)
        if (!is_comp[p])
            for (uint32_t m = p * p; m <= limit; m += p) is_comp[m] = 1;
    uint32_t cnt = 0;
    for (uint32_t i = 2; i <= limit; i++) if (!is_comp[i]) cnt++;
    uint32_t *ps = malloc(cnt * sizeof(uint32_t));
    uint32_t idx = 0;
    for (uint32_t i = 2; i <= limit; i++) if (!is_comp[i]) ps[idx++] = i;
    free(is_comp);
    *out_cnt = cnt;
    return ps;
}

static uint32_t choose_spectral_k(const mpz_t N) {
    static const uint32_t cands[] = {1,2,3,5,6,7,10,11,13,14,15,17,19,21,23,29,31,33,35,37,41,43,47,53,59,61,67,71};
    uint32_t np = 0, *ps = sieve_primes(350, &np);
    mpz_t kN; mpz_init(kN);
    uint32_t best_k = 1; double best_score = -1e9;
    for (size_t i = 0; i < sizeof(cands)/sizeof(cands[0]); i++) {
        uint32_t k = cands[i];
        mpz_mul_ui(kN, N, k);
        double sc = -0.5 * log((double)k);
        unsigned long r8 = mpz_fdiv_ui(kN, 8);
        if (r8 == 1) sc += 2.0 * log(2.0);
        else if (r8 == 5) sc += 0.5 * log(2.0);
        for (uint32_t j = 1; j < np; j++) {
            uint32_t p = ps[j];
            int leg = legendre_ui(kN, p);
            if (leg == 0) sc += log((double)p) / p;
            else if (leg == 1) sc += 2.0 * log((double)p) / p;
        }
        if (sc > best_score) { best_score = sc; best_k = k; }
    }
    mpz_clear(kN); free(ps);
    return best_k;
}

/* ---------- Relatie- en 1LP-Hashtabel structuren ---------- */
typedef struct { uint32_t idx; uint16_t exp; } ExpPair;

typedef struct {
    mpz_t lhs;       /* (Ax + B) mod N */
    mpz_t extra;     /* 1 of grote restpriem r voor 1LP */
    ExpPair *exps;
    uint32_t n_exps;
} Relation;

typedef struct {
    uint64_t lp;
    Relation rel;
    int occupied;
} PartialEntry;

/* ---------- Parallelle 64-bit GF(2) Gauss-Eliminatie ---------- */
static int solve_and_extract(const mpz_t N, Relation *rels, int n_rels,
                             const uint32_t *fb, int fb_len, mpz_t fac1, mpz_t fac2) {
    int w_m = (fb_len + 63) / 64;
    int w_h = (n_rels + 63) / 64;
    uint64_t *mat  = calloc((size_t)n_rels * w_m, sizeof(uint64_t));
    uint64_t *hist = calloc((size_t)n_rels * w_h, sizeof(uint64_t));

    for (int r = 0; r < n_rels; r++) {
        hist[(size_t)r * w_h + (r >> 6)] |= (1ULL << (r & 63));
        for (uint32_t k = 0; k < rels[r].n_exps; k++) {
            if (rels[r].exps[k].exp & 1) {
                uint32_t col = rels[r].exps[k].idx;
                mat[(size_t)r * w_m + (col >> 6)] ^= (1ULL << (col & 63));
            }
        }
    }

    int cur = 0;
    for (int col = 0; col < fb_len && cur < n_rels; col++) {
        int cw = col >> 6; uint64_t cb = 1ULL << (col & 63);
        int piv = -1;
        for (int r = cur; r < n_rels; r++) {
            if (mat[(size_t)r * w_m + cw] & cb) { piv = r; break; }
        }
        if (piv < 0) continue;
        if (piv != cur) {
            for (int w = 0; w < w_m; w++) {
                uint64_t t = mat[(size_t)cur * w_m + w];
                mat[(size_t)cur * w_m + w] = mat[(size_t)piv * w_m + w];
                mat[(size_t)piv * w_m + w] = t;
            }
            for (int w = 0; w < w_h; w++) {
                uint64_t t = hist[(size_t)cur * w_h + w];
                hist[(size_t)cur * w_h + w] = hist[(size_t)piv * w_h + w];
                hist[(size_t)piv * w_h + w] = t;
            }
        }
        uint64_t *m_piv = &mat[(size_t)cur * w_m];
        uint64_t *h_piv = &hist[(size_t)cur * w_h];
        #pragma omp parallel for schedule(static)
        for (int r = cur + 1; r < n_rels; r++) {
            uint64_t *m_r = &mat[(size_t)r * w_m];
            if (m_r[cw] & cb) {
                uint64_t *h_r = &hist[(size_t)r * w_h];
                for (int w = cw; w < w_m; w++) m_r[w] ^= m_piv[w];
                for (int w = 0;  w < w_h; w++) h_r[w] ^= h_piv[w];
            }
        }
        cur++;
    }

    /* Loop door nulruimte-vectoren (rijen cur .. n_rels-1) */
    uint32_t *tot_e = calloc(fb_len, sizeof(uint32_t));
    mpz_t X, Y, tmp, g;
    mpz_inits(X, Y, tmp, g, NULL);
    int found = 0;

    for (int r = cur; r < n_rels && !found; r++) {
        memset(tot_e, 0, fb_len * sizeof(uint32_t));
        mpz_set_ui(X, 1); mpz_set_ui(Y, 1);
        uint64_t *h_r = &hist[(size_t)r * w_h];
        for (int idx = 0; idx < n_rels; idx++) {
            if (h_r[idx >> 6] & (1ULL << (idx & 63))) {
                mpz_mul(X, X, rels[idx].lhs);   mpz_mod(X, X, N);
                mpz_mul(Y, Y, rels[idx].extra); mpz_mod(Y, Y, N);
                for (uint32_t k = 0; k < rels[idx].n_exps; k++)
                    tot_e[rels[idx].exps[k].idx] += rels[idx].exps[k].exp;
            }
        }
        for (int i = 1; i < fb_len; i++) {
            if (tot_e[i] >= 2) {
                mpz_set_ui(tmp, fb[i]);
                mpz_powm_ui(tmp, tmp, tot_e[i] / 2, N);
                mpz_mul(Y, Y, tmp); mpz_mod(Y, Y, N);
            }
        }
        mpz_sub(tmp, X, Y);
        mpz_gcd(g, tmp, N);
        if (mpz_cmp_ui(g, 1) > 0 && mpz_cmp(g, N) < 0) {
            mpz_set(fac1, g);
            mpz_divexact(fac2, N, g);
            found = 1;
        }
    }
    mpz_clears(X, Y, tmp, g, NULL);
    free(tot_e); free(mat); free(hist);
    return found;
}

/* ---------- Hoofdmotor: Parallelle Gray-Code SIQS ---------- */
static void ultimate_siqs_factor(const mpz_t N) {
    double t_start = omp_get_wtime();
    int digits = (int)mpz_sizeinbase(N, 10);
    uint32_t k = choose_spectral_k(N);
    mpz_t kN; mpz_init(kN); mpz_mul_ui(kN, N, k);

    /* Auto-tuning parameters op basis van aantal cijfers */
    uint32_t B, M; double slack;
    if      (digits <= 32) { B = 3500;    M = 32768;   slack = 22.0; }
    else if (digits <= 42) { B = 12000;   M = 65536;   slack = 25.0; }
    else if (digits <= 52) { B = 35000;   M = 131072;  slack = 28.0; }
    else if (digits <= 62) { B = 90000;   M = 262144;  slack = 31.0; }
    else if (digits <= 75) { B = 240000;  M = 524288;  slack = 34.0; }
    else if (digits <= 90) { B = 650000;  M = 1048576; slack = 37.0; }
    else                   { B = 1400000; M = 2097152; slack = 40.0; }

    /* Bouw factorbasis fb[0..fb_len-1] */
    uint32_t np = 0, *all_p = sieve_primes(B, &np);
    uint32_t *fb   = malloc((np + 2) * sizeof(uint32_t));
    uint32_t *tmem = malloc((np + 2) * sizeof(uint32_t));
    uint8_t  *logp = malloc((np + 2) * sizeof(uint8_t));

    int fb_len = 0;
    fb[fb_len] = 0; tmem[fb_len] = 0; logp[fb_len] = 0; fb_len++; /* idx 0 = teken -1 */
    fb[fb_len] = 2; tmem[fb_len] = 1; logp[fb_len] = (uint8_t)round(1.0 * LOG_SCALE); fb_len++;
    for (uint32_t i = 1; i < np; i++) {
        uint32_t p = all_p[i];
        int leg = legendre_ui(kN, p);
        if (leg == 1 || leg == 0) {
            fb[fb_len]   = p;
            tmem[fb_len] = (leg == 0) ? 0 : tonelli_shanks(mpz_fdiv_ui(kN, p), p);
            logp[fb_len] = (uint8_t)round(log2((double)p) * LOG_SCALE);
            fb_len++;
        }
    }
    free(all_p);

    /* Kies s (aantal priemfactoren in A) en doel-index in fb */
    double log2_A_target = 0.5 * (mpz_sizeinbase(kN, 2) + 1.0) - log2((double)M);
    int s = 3;
    while (s < MAX_S - 1 && pow(2.0, log2_A_target / s) > B * 0.22) s++;
    while (s > 3 && pow(2.0, log2_A_target / s) < 180.0) s--;
    double q_target = pow(2.0, log2_A_target / s);

    int q_center = 2;
    while (q_center < fb_len - 1 && fb[q_center] < (uint32_t)q_target) q_center++;
    int q_lo = q_center - 80; if (q_lo < 10) q_lo = 10;
    int q_hi = q_center + 80; if (q_hi >= fb_len) q_hi = fb_len - 1;

    double thresh_bits = 0.5 * mpz_sizeinbase(kN, 2) + log2((double)M) - 0.5 - slack;
    int thresh_scaled = (int)round(thresh_bits * LOG_SCALE);
    uint8_t tile_init = (thresh_scaled < 128) ? (uint8_t)(128 - thresh_scaled) : 0;
    int use_swar = (thresh_scaled < 128);
    uint64_t lp_bound = (uint64_t)B * (uint64_t)B;
    if (lp_bound > (1ULL << 38)) lp_bound = (1ULL << 38);

    int need = fb_len + 32;
    Relation *rels = malloc((need + 256) * sizeof(Relation));
    PartialEntry *ht = calloc(HT_SIZE, sizeof(PartialEntry));
    int n_rels = 0, n_full = 0, n_1lp = 0, n_partials = 0;
    uint64_t total_polys = 0;

    printf("=== ULTIMATE GRAY-CODE SIQS (C + GMP + OpenMP, %d threads) ===\n", omp_get_max_threads());
    printf("N = %d cijfers | k* = %u | B = %u | |FB| = %d | M = %u | s = %d (2^%d = %d polys/A)\n",
           digits, k, B, fb_len, M, s, s - 1, 1 << (s - 1));
    fflush(stdout);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x9E3779B97F4A7C15ULL ^ ((uint64_t)(tid + 1) * 0xBF58476D1CE4E5B9ULL);
        uint8_t *tile = aligned_alloc(64, TILE_SIZE);
        uint32_t *soln1 = malloc(fb_len * sizeof(uint32_t));
        uint32_t *soln2 = malloc(fb_len * sizeof(uint32_t));
        uint32_t *Bainv2[MAX_S];
        for (int j = 0; j < s; j++) Bainv2[j] = malloc(fb_len * sizeof(uint32_t));
        uint8_t *is_q = calloc(fb_len, 1);
        double last_print = omp_get_wtime();

        mpz_t A, B_cur, C, Bj[MAX_S], Aj, Qval, rem, lhs_val, tmp;
        mpz_inits(A, B_cur, C, Aj, Qval, rem, lhs_val, tmp, NULL);
        for (int j = 0; j < s; j++) mpz_init(Bj[j]);

        ExpPair *exp_buf = malloc(128 * sizeof(ExpPair));
        int q_idx[MAX_S], signs[MAX_S];

        while (1) {
            int done;
            #pragma omp atomic read
            done = n_rels;
            if (done >= need) break;

            /* Kies s unieke priemen q_0..q_{s-1} rond q_target */
            memset(is_q, 0, fb_len);
            int span = q_hi - q_lo + 1;
            for (int j = 0; j < s; j++) {
                int pick;
                do {
                    rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
                    pick = q_lo + (int)((rng * 2685821657736338717ULL) % span);
                } while (is_q[pick] || tmem[pick] == 0);
                q_idx[j] = pick;
                is_q[pick] = 1;
            }

            /* Bouw A = prod q_j en B_j */
            mpz_set_ui(A, 1);
            for (int j = 0; j < s; j++) mpz_mul_ui(A, A, fb[q_idx[j]]);
            mpz_set_ui(B_cur, 0);
            for (int j = 0; j < s; j++) {
                uint32_t qj = fb[q_idx[j]];
                mpz_divexact_ui(Aj, A, qj);
                int64_t aj_inv = mod_inv((int64_t)mpz_fdiv_ui(Aj, qj), qj);
                uint64_t gamma = ((uint64_t)tmem[q_idx[j]] * (uint64_t)aj_inv) % qj;
                if (gamma > qj / 2) gamma = qj - gamma;
                mpz_mul_ui(Bj[j], Aj, (unsigned long)gamma);
                mpz_add(B_cur, B_cur, Bj[j]);
                signs[j] = 1;
            }

            /* Precompute A^{-1} en Bainv2[j][i] eenmalig per A! */
            for (int i = 2; i < fb_len; i++) {
                if (is_q[i]) continue;
                uint32_t p = fb[i];
                int64_t ainv = mod_inv((int64_t)mpz_fdiv_ui(A, p), p);
                int64_t bmod = (int64_t)mpz_fdiv_ui(B_cur, p);
                int64_t tp   = (int64_t)tmem[i];
                int64_t r1 = ((tp - bmod) % (int64_t)p); if (r1 < 0) r1 += p;
                int64_t r2 = ((-tp - bmod) % (int64_t)p); if (r2 < 0) r2 += p;
                soln1[i] = (uint32_t)(((int64_t)r1 * ainv) % p);
                soln2[i] = (uint32_t)(((int64_t)r2 * ainv) % p);
                for (int j = 1; j < s; j++) {
                    int64_t bj_p = (int64_t)mpz_fdiv_ui(Bj[j], p);
                    Bainv2[j][i] = (uint32_t)(((2LL * bj_p % p) * ainv) % p);
                }
            }

            int num_polys = 1 << (s - 1);
            for (int m_poly = 0; m_poly < num_polys; m_poly++) {
                if (m_poly > 0) {
                    /* GRAY-CODE UPDATE: 1 optelling per priem, NUL delingen! */
                    int v = __builtin_ctz(m_poly) + 1;
                    signs[v] = -signs[v];
                    if (signs[v] < 0) {
                        mpz_submul_ui(B_cur, Bj[v], 2);
                        uint32_t *del = Bainv2[v];
                        for (int i = 2; i < fb_len; i++) {
                            if (is_q[i]) continue;
                            uint32_t p = fb[i], d = del[i];
                            uint32_t s1 = soln1[i] + d; if (s1 >= p) s1 -= p; soln1[i] = s1;
                            uint32_t s2 = soln2[i] + d; if (s2 >= p) s2 -= p; soln2[i] = s2;
                        }
                    } else {
                        mpz_addmul_ui(B_cur, Bj[v], 2);
                        uint32_t *del = Bainv2[v];
                        for (int i = 2; i < fb_len; i++) {
                            if (is_q[i]) continue;
                            uint32_t p = fb[i], d = del[i];
                            int32_t s1 = (int32_t)soln1[i] - (int32_t)d; if (s1 < 0) s1 += p; soln1[i] = (uint32_t)s1;
                            int32_t s2 = (int32_t)soln2[i] - (int32_t)d; if (s2 < 0) s2 += p; soln2[i] = (uint32_t)s2;
                        }
                    }
                }

                /* C = (B^2 - kN) / A */
                mpz_mul(C, B_cur, B_cur); mpz_sub(C, C, kN); mpz_divexact(C, C, A);

                /* L1-Cache Tile Zeef over [-M, M) in blokken van 32 KB */
                for (int64_t t_start = -(int64_t)M; t_start < (int64_t)M; t_start += TILE_SIZE) {
                    memset(tile, tile_init, TILE_SIZE);
                    for (int i = 2; i < fb_len; i++) {
                        if (is_q[i]) continue;
                        uint32_t p = fb[i]; uint8_t lp = logp[i];
                        int64_t d1 = (int64_t)soln1[i] - t_start;
                        int off1 = (int)(d1 % p); if (off1 < 0) off1 += p;
                        for (int pos = off1; pos < TILE_SIZE; pos += p) tile[pos] += lp;
                        if (soln2[i] != soln1[i]) {
                            int64_t d2 = (int64_t)soln2[i] - t_start;
                            int off2 = (int)(d2 % p); if (off2 < 0) off2 += p;
                            for (int pos = off2; pos < TILE_SIZE; pos += p) tile[pos] += lp;
                        }
                    }

                    /* 8-byte SWAR scan over het 32 KB blok */
                    for (int pos = 0; pos < TILE_SIZE; pos += 8) {
                        if (use_swar) {
                            uint64_t word; memcpy(&word, tile + pos, 8);
                            if (!(word & 0x8080808080808080ULL)) continue;
                        }
                        for (int b = 0; b < 8; b++) {
                            int idx_p = pos + b;
                            if (use_swar ? (tile[idx_p] < 128) : (tile[idx_p] < thresh_scaled)) continue;
                            int64_t x = t_start + idx_p;

                            /* Evalueer Q(x) = A*x^2 + 2*B*x + C */
                            mpz_mul_si(Qval, A, x);
                            mpz_addmul_ui(Qval, B_cur, 2);
                            mpz_mul_si(Qval, Qval, x);
                            mpz_add(Qval, Qval, C);
                            if (mpz_sgn(Qval) == 0) continue;

                            uint32_t ne = 0;
                            if (mpz_sgn(Qval) < 0) {
                                mpz_neg(rem, Qval);
                                exp_buf[ne++] = (ExpPair){0, 1};
                            } else {
                                mpz_set(rem, Qval);
                            }
                            /* Voeg de s factoren van A direct toe (+1 exponent elk!) */
                            for (int j = 0; j < s; j++) exp_buf[ne++] = (ExpPair){(uint32_t)q_idx[j], 1};

                            /* Factor 2 */
                            unsigned long e2 = mpz_scan1(rem, 0);
                            if (e2 > 0) {
                                mpz_tdiv_q_2exp(rem, rem, e2);
                                exp_buf[ne++] = (ExpPair){1, (uint16_t)e2};
                            }
                            /* Deel factoren uit FB weg (check eerst wortel-congruentie!) */
                            for (int i = 2; i < fb_len && mpz_cmp_ui(rem, 1) > 0; i++) {
                                uint32_t p = fb[i];
                                if (!is_q[i]) {
                                    int64_t xm = x % p; if (xm < 0) xm += p;
                                    if ((uint32_t)xm != soln1[i] && (uint32_t)xm != soln2[i]) continue;
                                }
                                if (mpz_divisible_ui_p(rem, p)) {
                                    uint16_t e = 0;
                                    do { mpz_divexact_ui(rem, rem, p); e++; } while (mpz_divisible_ui_p(rem, p));
                                    /* Merge als p in A zat */
                                    int merged = 0;
                                    if (is_q[i]) {
                                        for (uint32_t u = 0; u < ne; u++)
                                            if (exp_buf[u].idx == (uint32_t)i) { exp_buf[u].exp += e; merged = 1; break; }
                                    }
                                    if (!merged && ne < 126) exp_buf[ne++] = (ExpPair){(uint32_t)i, e};
                                }
                            }

                            int is_smooth = (mpz_cmp_ui(rem, 1) == 0);
                            int is_1lp = (!is_smooth && mpz_fits_ulong_p(rem) && mpz_get_ui(rem) < lp_bound);
                            if (!is_smooth && !is_1lp) continue;

                            /* lhs = (A*x + B) mod N */
                            mpz_mul_si(lhs_val, A, x);
                            mpz_add(lhs_val, lhs_val, B_cur);
                            mpz_mod(lhs_val, lhs_val, N);

                            #pragma omp critical
                            {
                                if (n_rels < need) {
                                    if (is_smooth) {
                                        /* Volledige relatie: (Ax+B)^2 = A*Q(x)  (mod N) */
                                        Relation *R = &rels[n_rels];
                                        mpz_init_set(R->lhs, lhs_val);
                                        mpz_init_set_ui(R->extra, 1);
                                        R->n_exps = ne;
                                        R->exps = malloc(ne * sizeof(ExpPair));
                                        memcpy(R->exps, exp_buf, ne * sizeof(ExpPair));
                                        n_rels++; n_full++;
                                    } else {
                                        /* 1 Large Prime: zoek partner met dezelfde restpriem r */
                                        uint64_t lp = mpz_get_ui(rem);
                                        uint64_t h = (lp * 0x9E3779B97F4A7C15ULL) >> (64 - HT_BITS);
                                        int found = 0; uint32_t probes = 0;
                                        while (ht[h].occupied && probes < HT_SIZE) {
                                            if (ht[h].lp == lp) { found = 1; break; }
                                            h = (h + 1) & HT_MASK; probes++;
                                        }
                                        if (found) {
                                            /* Combineer: (lhs1*lhs2)^2 = S1*S2*r^2  -> extra = r */
                                            PartialEntry *E = &ht[h];
                                            Relation *R = &rels[n_rels];
                                            mpz_init(R->lhs);
                                            mpz_mul(R->lhs, E->rel.lhs, lhs_val);
                                            mpz_mod(R->lhs, R->lhs, N);
                                            mpz_init_set_ui(R->extra, (unsigned long)lp);
                                            R->n_exps = ne + E->rel.n_exps;
                                            R->exps = malloc(R->n_exps * sizeof(ExpPair));
                                            memcpy(R->exps, E->rel.exps, E->rel.n_exps * sizeof(ExpPair));
                                            memcpy(R->exps + E->rel.n_exps, exp_buf, ne * sizeof(ExpPair));
                                            n_rels++; n_1lp++;
                                        } else if (probes < HT_SIZE) {
                                            PartialEntry *E = &ht[h];
                                            E->lp = lp; E->occupied = 1;
                                            mpz_init_set(E->rel.lhs, lhs_val);
                                            mpz_init_set_ui(E->rel.extra, 1);
                                            E->rel.n_exps = ne;
                                            E->rel.exps = malloc(ne * sizeof(ExpPair));
                                            memcpy(E->rel.exps, exp_buf, ne * sizeof(ExpPair));
                                            n_partials++;
                                        }
                                    }
                                }
                            } /* einde critical */
                        } /* b */
                    } /* pos */
                } /* tiles */
            } /* polys van deze A */

            #pragma omp atomic
            total_polys += (uint64_t)num_polys;

            if (tid == 0) {
                double now = omp_get_wtime();
                if (now - last_print > 3.0) {
                    last_print = now;
                    int nr, nf, nl, npt; uint64_t tp;
                    #pragma omp critical
                    { nr = n_rels; nf = n_full; nl = n_1lp; npt = n_partials; tp = total_polys; }
                    printf("\r  [%6.0fs] relaties %d/%d (full %d, 1LP %d, partials %d) | polys %llu   ",
                           now - t_start, nr, need, nf, nl, npt, (unsigned long long)tp);
                    fflush(stdout);
                }
            }
        } /* while */

        free(tile); free(soln1); free(soln2); free(is_q); free(exp_buf);
        for (int j = 0; j < s; j++) { free(Bainv2[j]); mpz_clear(Bj[j]); }
        mpz_clears(A, B_cur, C, Aj, Qval, rem, lhs_val, tmp, NULL);
    } /* einde parallel */

    double t_sieve = omp_get_wtime() - t_start;
    printf("\nZeven klaar: %d relaties (%d full + %d via 1LP, %d ongepaarde partials) | %llu polynomen | %.1fs\n",
           n_rels, n_full, n_1lp, n_partials, (unsigned long long)total_polys, t_sieve);
    printf("Lineaire algebra: %d x %d GF(2)-matrix ...\n", n_rels, fb_len);
    fflush(stdout);

    mpz_t f1, f2; mpz_inits(f1, f2, NULL);
    int ok = solve_and_extract(N, rels, n_rels, fb, fb_len, f1, f2);
    double t_total = omp_get_wtime() - t_start;
    if (ok) {
        mpz_t chk; mpz_init(chk); mpz_mul(chk, f1, f2);
        gmp_printf("\nFACTOR GEVONDEN (%.1fs totaal):\n  p = %Zd\n  q = %Zd\n  p*q == N: %s\n",
                   t_total, f1, f2, mpz_cmp(chk, N) == 0 ? "ja" : "NEE!");
        mpz_clear(chk);
    } else {
        printf("\nGeen niet-triviale factor uit %d afhankelijkheden (%.1fs). Herstart geeft andere polynomen.\n",
               n_rels - fb_len, t_total);
    }

    /* Opruimen */
    for (int i = 0; i < n_rels; i++) { mpz_clears(rels[i].lhs, rels[i].extra, NULL); free(rels[i].exps); }
    for (int i = 0; i < HT_SIZE; i++) if (ht[i].occupied) {
        mpz_clears(ht[i].rel.lhs, ht[i].rel.extra, NULL); free(ht[i].rel.exps);
    }
    free(rels); free(ht); free(fb); free(tmem); free(logp);
    mpz_clears(f1, f2, kN, NULL);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Gebruik: %s <N>\n", argv[0]);
        return 1;
    }
    mpz_t N; mpz_init(N);
    if (mpz_set_str(N, argv[1], 10) != 0 || mpz_cmp_ui(N, 4) < 0) {
        fprintf(stderr, "Ongeldig getal.\n");
        return 1;
    }
    if (mpz_probab_prime_p(N, 30)) { gmp_printf("%Zd is (waarschijnlijk) priem.\n", N); return 0; }

    /* Triviale gevallen eerst: kleine factoren, perfecte machten */
    uint32_t np = 0, *ps = sieve_primes(100000, &np);
    for (uint32_t i = 0; i < np; i++) {
        if (mpz_divisible_ui_p(N, ps[i])) {
            mpz_t q; mpz_init(q); mpz_divexact_ui(q, N, ps[i]);
            gmp_printf("Kleine factor: %u * %Zd\n", ps[i], q);
            mpz_clear(q); free(ps); return 0;
        }
    }
    free(ps);
    if (mpz_perfect_power_p(N)) {
        mpz_t r; mpz_init(r);
        for (unsigned long e = 2; e <= mpz_sizeinbase(N, 2); e++)
            if (mpz_root(r, N, e)) { gmp_printf("Perfecte macht: %Zd^%lu\n", r, e); break; }
        mpz_clear(r); return 0;
    }

    ultimate_siqs_factor(N);
    mpz_clear(N);
    return 0;
}
