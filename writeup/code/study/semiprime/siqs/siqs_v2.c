#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <gmp.h>
#include <omp.h>

#define TILE_BITS  15
#define TILE_SIZE  (1U << TILE_BITS)   /* 32768 bytes = 100% L1-cache */
#define TILE_MASK  (TILE_SIZE - 1U)
#define SMALL_SKIP 31U                 /* sla p < 31 over in zeef (wel in trial div!) */
#define SMALL_LIM  16384U              /* <= 16384: L1 carryover; > 16384: 4B bucket */
#define MAX_S      12
#define LOG_SCALE  0.75
#define HT_BITS    22                  /* 4.19M slots -> veilig voor RSA-100 1LP */
#define HT_SIZE    (1U << HT_BITS)
#define HT_MASK    (HT_SIZE - 1U)
#define MAX_HITS   1024
#define MAX_LARGE  16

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
    int64_t c = mod_pow(z, q, p), t = mod_pow((int64_t)n, q, p), r = mod_pow((int64_t)n, (q + 1) / 2, p);
    while (t != 1) {
        uint32_t i = 1;
        int64_t tmp = ((__int128)t * t) % p;
        while (tmp != 1) { tmp = ((__int128)tmp * tmp) % p; i++; }
        int64_t b = mod_pow(c, 1LL << (m - i - 1), p);
        m = i; c = ((__int128)b * b) % p; t = ((__int128)t * c) % p; r = ((__int128)r * b) % p;
    }
    return (uint32_t)r;
}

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

/* ---------- Relaties & 1LP-Hashtabel ---------- */
typedef struct { uint32_t idx; uint16_t exp; } ExpPair;

typedef struct {
    mpz_t lhs;
    mpz_t extra;
    ExpPair *exps;
    uint32_t n_exps;
} Relation;

typedef struct {
    uint64_t lp;
    Relation rel;
    int occupied;
} PartialEntry;

/* ---------- Bucket helper (dynamisch groeiend, 4 bytes per treffer) ---------- */
typedef struct {
    uint32_t *data;
    uint32_t cnt;
    uint32_t cap;
} Bucket;

static inline void bucket_push(Bucket *b, uint32_t entry) {
    if (__builtin_expect(b->cnt == b->cap, 0)) {
        b->cap *= 2;
        b->data = realloc(b->data, b->cap * sizeof(uint32_t));
    }
    b->data[b->cnt++] = entry;
}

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
        for (int r = cur; r < n_rels; r++)
            if (mat[(size_t)r * w_m + cw] & cb) { piv = r; break; }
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

    uint32_t *tot_e = calloc(fb_len, sizeof(uint32_t));
    mpz_t X, Y, tmp, g; mpz_inits(X, Y, tmp, g, NULL);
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
            mpz_set(fac1, g); mpz_divexact(fac2, N, g); found = 1;
        }
    }
    mpz_clears(X, Y, tmp, g, NULL);
    free(tot_e); free(mat); free(hist);
    return found;
}

/* Deel p volledig uit rem; voeg exponent toe (merge als idx al aanwezig). */
static inline void divide_out(mpz_t rem, uint32_t p, uint32_t idx, ExpPair *exp_buf, uint32_t *ne) {
    if (!mpz_divisible_ui_p(rem, p)) return;
    uint16_t e = 0;
    do { mpz_divexact_ui(rem, rem, p); e++; } while (mpz_divisible_ui_p(rem, p));
    for (uint32_t u = 0; u < *ne; u++)
        if (exp_buf[u].idx == idx) { exp_buf[u].exp += e; return; }
    if (*ne < 250) exp_buf[(*ne)++] = (ExpPair){idx, e};
}

static uint32_t g_B = 0, g_M = 0, g_lpm = 0; static double g_slack = 0;

/* ---------- Hoofdmotor v2: Bucket-Sieve + Zero-Modulo Gray-Code SIQS ---------- */
static void ultimate_siqs_v2(const mpz_t N) {
    double t_start = omp_get_wtime();
    int digits = (int)mpz_sizeinbase(N, 10);
    uint32_t k = choose_spectral_k(N);
    mpz_t kN; mpz_init(kN); mpz_mul_ui(kN, N, k);

    /* Geoptimaliseerde 1LP-parameters (veel lichtere FB en scherpere slack!) */
    uint32_t B, M; double slack; uint64_t lp_bound;
    if      (digits <= 32) { B = 3500;   M = 32768;   slack = 22.0; lp_bound = (uint64_t)B * B; }
    else if (digits <= 42) { B = 12000;  M = 65536;   slack = 24.0; lp_bound = (uint64_t)B * 100ULL; }
    else if (digits <= 56) { B = 40000;  M = 131072;  slack = 26.5; lp_bound = (uint64_t)B * 150ULL; }
    else if (digits <= 72) { B = 130000; M = 262144;  slack = 28.5; lp_bound = (uint64_t)B * 200ULL; }
    else if (digits <= 88) { B = 320000; M = 524288;  slack = 30.5; lp_bound = (uint64_t)B * 250ULL; }
    else                   { B = 650000; M = 1048576; slack = 32.0; lp_bound = 200000000ULL; }
    /* Optionele overrides: argv[2]=B argv[3]=M argv[4]=lp_mult argv[5]=slack */
    if (g_B)  B = g_B;
    if (g_M)  M = g_M;
    if (g_lpm) lp_bound = (uint64_t)B * (uint64_t)g_lpm;
    if (g_slack > 0) slack = g_slack;

    uint32_t SIEVE_LEN = 2U * M;
    uint32_t NUM_TILES = SIEVE_LEN >> TILE_BITS;

    /* Bouw factorbasis */
    uint32_t np = 0, *all_p = sieve_primes(B, &np);
    uint32_t *fb   = malloc((np + 2) * sizeof(uint32_t));
    uint32_t *tmem = malloc((np + 2) * sizeof(uint32_t));
    uint8_t  *logp = malloc((np + 2) * sizeof(uint8_t));

    int fb_len = 0;
    fb[fb_len] = 0; tmem[fb_len] = 0; logp[fb_len] = 0; fb_len++;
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

    /* Splits FB in: tiny (<31), small (31..16384 -> L1 carryover), large (>16384 -> 4B buckets) */
    int small_start = 2;
    while (small_start < fb_len && fb[small_start] < SMALL_SKIP) small_start++;
    int small_end = small_start;
    while (small_end < fb_len && fb[small_end] <= SMALL_LIM) small_end++;

    /* Kies s en doelbereik voor q_j | A */
    double log2_A_target = 0.5 * (mpz_sizeinbase(kN, 2) + 1.0) - log2((double)M);
    int s = 3;
    while (s < MAX_S - 1 && pow(2.0, log2_A_target / s) > B * 0.15) s++;
    while (s > 3 && pow(2.0, log2_A_target / s) < 250.0) s--;
    double q_target = pow(2.0, log2_A_target / s);

    int q_center = small_start;
    while (q_center < fb_len - 1 && fb[q_center] < (uint32_t)q_target) q_center++;
    int q_lo = q_center - 100; if (q_lo < small_start) q_lo = small_start;
    int q_hi = q_center + 100; if (q_hi >= fb_len) q_hi = fb_len - 1;

    /* Compenseer drempel voor overgeslagen kleine priemen (<31) */
    double skip_avg_bits = 1.5;
    for (int i = 2; i < small_start; i++) skip_avg_bits += 2.0 * log2((double)fb[i]) / fb[i];
    double thresh_bits = 0.5 * mpz_sizeinbase(kN, 2) + log2((double)M) - 0.5 - slack - skip_avg_bits;
    int thresh_scaled = (int)round(thresh_bits * LOG_SCALE);
    if (thresh_scaled < 1) thresh_scaled = 1;
    uint8_t tile_init = (thresh_scaled < 128) ? (uint8_t)(128 - thresh_scaled) : 0;
    int use_swar = (thresh_scaled < 128);

    int need = fb_len + 32;
    Relation *rels = malloc((need + 256) * sizeof(Relation));
    PartialEntry *ht = calloc(HT_SIZE, sizeof(PartialEntry));
    int n_rels = 0, n_full = 0, n_1lp = 0, n_partials = 0;
    uint64_t total_polys = 0;

    printf("=== ULTIMATE SIQS v2 (BUCKET-SIEVE + ZERO-MOD L1 + BUCKET-TRIAL-DIV, %d threads) ===\n",
           omp_get_max_threads());
    printf("N = %d cijfers | k* = %u | B = %u | |FB| = %d (small=%d, bucket=%d) | M = %u (%u tiles) | s = %d\n",
           digits, k, B, fb_len, small_end - small_start, fb_len - small_end, M, NUM_TILES, s);
    fflush(stdout);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x9E3779B97F4A7C15ULL ^ ((uint64_t)(tid + 1) * 0xBF58476D1CE4E5B9ULL);
        uint8_t  *tile   = aligned_alloc(64, TILE_SIZE);
        uint32_t *soln1  = malloc(fb_len * sizeof(uint32_t)); /* verschoven met +M (u in [0, 2M)) */
        uint32_t *soln2  = malloc(fb_len * sizeof(uint32_t));
        uint32_t *cur1   = malloc(small_end * sizeof(uint32_t));
        uint32_t *cur2   = malloc(small_end * sizeof(uint32_t));
        uint32_t *Bainv2[MAX_S];
        for (int j = 0; j < s; j++) Bainv2[j] = malloc(fb_len * sizeof(uint32_t));
        uint8_t  *is_q   = calloc(fb_len, 1);
        double last_print = omp_get_wtime();

        Bucket *buckets = malloc(NUM_TILES * sizeof(Bucket));
        for (uint32_t t = 0; t < NUM_TILES; t++) {
            buckets[t].cap  = 8192;
            buckets[t].cnt  = 0;
            buckets[t].data = malloc(buckets[t].cap * sizeof(uint32_t));
        }

        /* Snelle hit-tabel per tile zodat we bucket[t] max 1x scannen per tile */
        uint32_t *hit_pos = malloc(MAX_HITS * sizeof(uint32_t));
        int32_t  *hit_slot = malloc(TILE_SIZE * sizeof(int32_t));
        memset(hit_slot, -1, TILE_SIZE * sizeof(int32_t));
        uint32_t (*hit_large)[MAX_LARGE] = malloc(MAX_HITS * sizeof(*hit_large));
        uint8_t  *hit_large_cnt = malloc(MAX_HITS);

        mpz_t A, B_cur, C, Bj[MAX_S], Aj, Qval, rem, lhs_val;
        mpz_inits(A, B_cur, C, Aj, Qval, rem, lhs_val, NULL);
        for (int j = 0; j < s; j++) mpz_init(Bj[j]);

        ExpPair *exp_buf = malloc(256 * sizeof(ExpPair));
        int q_idx[MAX_S], signs[MAX_S];

        while (1) {
            int done;
            #pragma omp atomic read
            done = n_rels;
            if (done >= need) break;

            memset(is_q, 0, fb_len);
            int span = q_hi - q_lo + 1;
            for (int j = 0; j < s; j++) {
                int pick;
                do {
                    rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
                    pick = q_lo + (int)((rng * 2685821657736338717ULL) % span);
                } while (is_q[pick] || tmem[pick] == 0);
                q_idx[j] = pick; is_q[pick] = 1;
            }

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

            /* Precompute verschoven wortels u = (x + M) mod p en Bainv2 eenmalig per A */
            for (int i = small_start; i < fb_len; i++) {
                if (is_q[i]) continue;
                uint32_t p = fb[i];
                int64_t ainv = mod_inv((int64_t)mpz_fdiv_ui(A, p), p);
                int64_t bmod = (int64_t)mpz_fdiv_ui(B_cur, p);
                int64_t tp   = (int64_t)tmem[i];
                int64_t r1 = ((tp - bmod) % (int64_t)p);  if (r1 < 0) r1 += p;
                int64_t r2 = ((-tp - bmod) % (int64_t)p); if (r2 < 0) r2 += p;
                soln1[i] = (uint32_t)((((int64_t)r1 * ainv) % p + M) % p);
                soln2[i] = (uint32_t)((((int64_t)r2 * ainv) % p + M) % p);
                for (int j = 1; j < s; j++) {
                    int64_t bj_p = (int64_t)mpz_fdiv_ui(Bj[j], p);
                    Bainv2[j][i] = (uint32_t)(((2LL * bj_p % p) * ainv) % p);
                }
            }

            int num_polys = 1 << (s - 1);
            for (int m_poly = 0; m_poly < num_polys; m_poly++) {
                if (m_poly > 0) {
                    int v = __builtin_ctz(m_poly) + 1;
                    signs[v] = -signs[v];
                    uint32_t *del = Bainv2[v];
                    if (signs[v] < 0) {
                        mpz_submul_ui(B_cur, Bj[v], 2);
                        for (int i = small_start; i < fb_len; i++) {
                            if (is_q[i]) continue;
                            uint32_t p = fb[i], d = del[i];
                            uint32_t s1 = soln1[i] + d; if (s1 >= p) s1 -= p; soln1[i] = s1;
                            uint32_t s2 = soln2[i] + d; if (s2 >= p) s2 -= p; soln2[i] = s2;
                        }
                    } else {
                        mpz_addmul_ui(B_cur, Bj[v], 2);
                        for (int i = small_start; i < fb_len; i++) {
                            if (is_q[i]) continue;
                            uint32_t p = fb[i], d = del[i];
                            int32_t s1 = (int32_t)soln1[i] - (int32_t)d; if (s1 < 0) s1 += p; soln1[i] = (uint32_t)s1;
                            int32_t s2 = (int32_t)soln2[i] - (int32_t)d; if (s2 < 0) s2 += p; soln2[i] = (uint32_t)s2;
                        }
                    }
                }

                mpz_mul(C, B_cur, B_cur); mpz_sub(C, C, kN); mpz_divexact(C, C, A);

                /* 1) Vul buckets eenmalig voor alle grote priemen p > 16384 (NUL modulo!) */
                for (uint32_t t = 0; t < NUM_TILES; t++) buckets[t].cnt = 0;
                for (int i = small_end; i < fb_len; i++) {
                    if (is_q[i]) continue;
                    uint32_t p = fb[i];
                    uint32_t tag = ((uint32_t)i) << TILE_BITS;
                    for (uint32_t pos = soln1[i]; pos < SIEVE_LEN; pos += p)
                        bucket_push(&buckets[pos >> TILE_BITS], tag | (pos & TILE_MASK));
                    if (soln2[i] != soln1[i]) {
                        for (uint32_t pos = soln2[i]; pos < SIEVE_LEN; pos += p)
                            bucket_push(&buckets[pos >> TILE_BITS], tag | (pos & TILE_MASK));
                    }
                }

                /* Init L1 carryover-offsets voor kleine priemen 31..16384 */
                memcpy(cur1 + small_start, soln1 + small_start, (small_end - small_start) * sizeof(uint32_t));
                memcpy(cur2 + small_start, soln2 + small_start, (small_end - small_start) * sizeof(uint32_t));

                /* 2) Verwerk elke 32 KB tile volledig in L1-cache! */
                for (uint32_t t = 0; t < NUM_TILES; t++) {
                    memset(tile, tile_init, TILE_SIZE);

                    /* 2a) Kleine priemen (31..16384) met ZERO-MODULO carryover */
                    for (int i = small_start; i < small_end; i++) {
                        if (is_q[i]) continue;
                        uint32_t p = fb[i]; uint8_t lp = logp[i];
                        uint32_t pos = cur1[i];
                        while (pos < TILE_SIZE) { tile[pos] += lp; pos += p; }
                        cur1[i] = pos - TILE_SIZE;
                        if (soln2[i] != soln1[i]) {
                            pos = cur2[i];
                            while (pos < TILE_SIZE) { tile[pos] += lp; pos += p; }
                            cur2[i] = pos - TILE_SIZE;
                        }
                    }

                    /* 2b) Dump grote priemen uit bucket[t] (100% L1-write!) */
                    uint32_t *bdata = buckets[t].data;
                    uint32_t bcnt = buckets[t].cnt;
                    for (uint32_t k_b = 0; k_b < bcnt; k_b++) {
                        uint32_t e = bdata[k_b];
                        tile[e & TILE_MASK] += logp[e >> TILE_BITS];
                    }

                    /* 2c) 8-byte SWAR scan -> verzamel overlevende hits */
                    int n_hits = 0;
                    for (uint32_t pos = 0; pos < TILE_SIZE; pos += 8) {
                        if (use_swar) {
                            uint64_t word; memcpy(&word, tile + pos, 8);
                            if (!(word & 0x8080808080808080ULL)) continue;
                        }
                        for (uint32_t b = 0; b < 8; b++) {
                            uint32_t idx_p = pos + b;
                            if (use_swar ? (tile[idx_p] >= 128) : (tile[idx_p] >= (uint8_t)thresh_scaled)) {
                                if (n_hits < MAX_HITS) {
                                    hit_slot[idx_p] = n_hits;
                                    hit_pos[n_hits] = idx_p;
                                    hit_large_cnt[n_hits] = 0;
                                    n_hits++;
                                }
                            }
                        }
                    }
                    if (n_hits == 0) continue;

                    /* 2d) Eén extra pass over bucket[t]: welke grote priemen raken een hit? */
                    for (uint32_t k_b = 0; k_b < bcnt; k_b++) {
                        uint32_t e = bdata[k_b];
                        int32_t slot = hit_slot[e & TILE_MASK];
                        if (slot >= 0 && hit_large_cnt[slot] < MAX_LARGE)
                            hit_large[slot][hit_large_cnt[slot]++] = e >> TILE_BITS;
                    }

                    /* 2e) Bucket-trial-division per hit */
                    for (int h = 0; h < n_hits; h++) {
                        uint32_t idx_p = hit_pos[h];
                        hit_slot[idx_p] = -1;                       /* tabel weer schoon */
                        uint32_t u = (t << TILE_BITS) + idx_p;      /* u = x + M */
                        int64_t x = (int64_t)u - (int64_t)M;

                        /* Q(x) = A*x^2 + 2*B*x + C */
                        mpz_mul_si(Qval, A, x);
                        mpz_addmul_ui(Qval, B_cur, 2);
                        mpz_mul_si(Qval, Qval, x);
                        mpz_add(Qval, Qval, C);
                        if (mpz_sgn(Qval) == 0) continue;

                        uint32_t ne = 0;
                        if (mpz_sgn(Qval) < 0) { mpz_neg(rem, Qval); exp_buf[ne++] = (ExpPair){0, 1}; }
                        else                    mpz_set(rem, Qval);
                        /* De s factoren van A (relatie is (Ax+B)^2 = A*Q(x)) */
                        for (int j = 0; j < s; j++) exp_buf[ne++] = (ExpPair){(uint32_t)q_idx[j], 1};

                        /* Factor 2 */
                        unsigned long e2 = mpz_scan1(rem, 0);
                        if (e2 > 0) { mpz_tdiv_q_2exp(rem, rem, e2); exp_buf[ne++] = (ExpPair){1, (uint16_t)e2}; }

                        /* Tiny priemen 3..29: niet gezeefd, dus directe deling */
                        for (int i = 2; i < small_start; i++)
                            divide_out(rem, fb[i], (uint32_t)i, exp_buf, &ne);

                        /* q_j kunnen Q(x) ook delen (zelden) */
                        for (int j = 0; j < s; j++)
                            divide_out(rem, fb[q_idx[j]], (uint32_t)q_idx[j], exp_buf, &ne);

                        /* Kleine priemen 31..16384: wortel-check, 1 modulo per priem */
                        for (int i = small_start; i < small_end && mpz_cmp_ui(rem, 1) > 0; i++) {
                            if (is_q[i]) continue;
                            uint32_t p = fb[i];
                            uint32_t um = u % p;
                            if (um != soln1[i] && um != soln2[i]) continue;
                            divide_out(rem, p, (uint32_t)i, exp_buf, &ne);
                        }

                        /* Grote priemen: exact die uit de bucket die dit punt raakten */
                        for (uint32_t c = 0; c < hit_large_cnt[h] && mpz_cmp_ui(rem, 1) > 0; c++) {
                            uint32_t i = hit_large[h][c];
                            divide_out(rem, fb[i], i, exp_buf, &ne);
                        }

                        int is_smooth = (mpz_cmp_ui(rem, 1) == 0);
                        int is_1lp = (!is_smooth && mpz_fits_ulong_p(rem) && mpz_get_ui(rem) < lp_bound
                                      && mpz_get_ui(rem) > B);
                        if (!is_smooth && !is_1lp) continue;

                        mpz_mul_si(lhs_val, A, x);
                        mpz_add(lhs_val, lhs_val, B_cur);
                        mpz_mod(lhs_val, lhs_val, N);

                        #pragma omp critical
                        {
                            if (n_rels < need) {
                                if (is_smooth) {
                                    Relation *R = &rels[n_rels];
                                    mpz_init_set(R->lhs, lhs_val);
                                    mpz_init_set_ui(R->extra, 1);
                                    R->n_exps = ne;
                                    R->exps = malloc(ne * sizeof(ExpPair));
                                    memcpy(R->exps, exp_buf, ne * sizeof(ExpPair));
                                    n_rels++; n_full++;
                                } else {
                                    uint64_t lp = mpz_get_ui(rem);
                                    uint64_t hh = (lp * 0x9E3779B97F4A7C15ULL) >> (64 - HT_BITS);
                                    int found = 0; uint32_t probes = 0;
                                    while (ht[hh].occupied && probes < HT_SIZE) {
                                        if (ht[hh].lp == lp) { found = 1; break; }
                                        hh = (hh + 1) & HT_MASK; probes++;
                                    }
                                    if (found) {
                                        PartialEntry *E = &ht[hh];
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
                                        PartialEntry *E = &ht[hh];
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
                        }
                    } /* hits */
                } /* tiles */
            } /* polys */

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

        for (uint32_t t = 0; t < NUM_TILES; t++) free(buckets[t].data);
        free(buckets); free(hit_pos); free(hit_slot); free(hit_large); free(hit_large_cnt);
        free(tile); free(soln1); free(soln2); free(cur1); free(cur2); free(is_q); free(exp_buf);
        for (int j = 0; j < s; j++) { free(Bainv2[j]); mpz_clear(Bj[j]); }
        mpz_clears(A, B_cur, C, Aj, Qval, rem, lhs_val, NULL);
    } /* parallel */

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

    for (int i = 0; i < n_rels; i++) { mpz_clears(rels[i].lhs, rels[i].extra, NULL); free(rels[i].exps); }
    for (uint32_t i = 0; i < HT_SIZE; i++) if (ht[i].occupied) {
        mpz_clears(ht[i].rel.lhs, ht[i].rel.extra, NULL); free(ht[i].rel.exps);
    }
    free(rels); free(ht); free(fb); free(tmem); free(logp);
    mpz_clears(f1, f2, kN, NULL);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "Gebruik: %s <N>\n", argv[0]); return 1; }
    mpz_t N; mpz_init(N);
    if (mpz_set_str(N, argv[1], 10) != 0 || mpz_cmp_ui(N, 4) < 0) { fprintf(stderr, "Ongeldig getal.\n"); return 1; }
    if (argc > 2) g_B = (uint32_t)strtoul(argv[2], NULL, 10);
    if (argc > 3) g_M = (uint32_t)strtoul(argv[3], NULL, 10);
    if (argc > 4) g_lpm = (uint32_t)strtoul(argv[4], NULL, 10);
    if (argc > 5) g_slack = strtod(argv[5], NULL);
    if (mpz_probab_prime_p(N, 30)) { gmp_printf("%Zd is (waarschijnlijk) priem.\n", N); return 0; }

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

    ultimate_siqs_v2(N);
    mpz_clear(N);
    return 0;
}
