#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <gmp.h>
#include <omp.h>

#define TILE_BITS  15
#define TILE_SIZE  (1U << TILE_BITS)   /* 32 KB: 100% L1d-cache */
#define TILE_MASK  (TILE_SIZE - 1U)
#define SMALL_SKIP 31U
#define SMALL_LIM  16384U
#define MAX_S      12
#define LOG_SCALE  0.75
#define VHT_BITS   21                  /* 2.09M vertex slots voor 1LP/2LP cycle-graph */
#define VHT_SIZE   (1U << VHT_BITS)
#define VHT_MASK   (VHT_SIZE - 1U)
#define MAX_CYCLE  16
#define MAX_HITS   2048
#define MAX_LARGE  16

/* ---------- 64-bit Aritmetiek, Deterministische MR & Brent Pollard-Rho ---------- */
static inline uint64_t mulmod64(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)(((__uint128_t)a * b) % m);
}

static uint64_t powmod64(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1; a %= m;
    while (e > 0) {
        if (e & 1) r = mulmod64(r, a, m);
        a = mulmod64(a, a, m);
        e >>= 1;
    }
    return r;
}

static inline uint64_t gcd64(uint64_t a, uint64_t b) {
    while (b) { uint64_t t = a % b; a = b; b = t; }
    return a;
}

/* 100% deterministische Miller-Rabin voor ALLE 64-bit integers (Sinclair bases) */
static int is_prime_64(uint64_t n) {
    if (n < 2) return 0;
    static const uint32_t sp[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (int i = 0; i < 12; i++) {
        if (n == sp[i]) return 1;
        if (n % sp[i] == 0) return 0;
    }
    uint64_t d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    static const uint64_t bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022ULL};
    for (int i = 0; i < 7; i++) {
        uint64_t a = bases[i] % n;
        if (a == 0) continue;
        uint64_t x = powmod64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int r = 1; r < s; r++) {
            x = mulmod64(x, x, n);
            if (x == n - 1) { ok = 1; break; }
        }
        if (!ok) return 0;
    }
    return 1;
}

/* Ultrasnelle 64-bit Brent Pollard-Rho voor 2LP semipriem-cofactoren (< 2 us!) */
static uint64_t brent_rho_64(uint64_t n) {
    if ((n & 1) == 0) return 2;
    for (uint64_t c = 1; c <= 5; c++) {
        uint64_t y = 2, r = 1, q = 1, g = 1, x = 2, ys = 2;
        uint32_t steps = 0;
        while (g == 1 && steps < 512) {
            x = y;
            for (uint64_t i = 0; i < r; i++) y = (mulmod64(y, y, n) + c) % n;
            uint64_t k = 0;
            while (k < r && g == 1 && steps < 512) {
                ys = y;
                uint64_t lim = (r - k < 32) ? (r - k) : 32;
                for (uint64_t i = 0; i < lim; i++) {
                    y = (mulmod64(y, y, n) + c) % n;
                    uint64_t diff = (x > y) ? (x - y) : (y - x);
                    q = mulmod64(q, diff, n);
                }
                g = gcd64(q, n);
                k += lim; steps += (uint32_t)lim;
            }
            r <<= 1;
        }
        if (g == n) {
            do {
                ys = (mulmod64(ys, ys, n) + c) % n;
                uint64_t diff = (x > ys) ? (x - ys) : (ys - x);
                g = gcd64(diff, n);
            } while (g == 1);
        }
        if (g > 1 && g < n) return g;
    }
    return 0;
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
    uint64_t res = powmod64(r, (p - 1) / 2, p);
    return (res == p - 1) ? -1 : (int)res;
}

static uint32_t tonelli_shanks(uint64_t n, uint32_t p) {
    n %= p;
    if (n == 0 || p == 2) return (uint32_t)n;
    if ((p & 3) == 3) return (uint32_t)powmod64(n, (p + 1) / 4, p);
    uint32_t q = p - 1, s = 0;
    while ((q & 1) == 0) { q >>= 1; s++; }
    uint32_t z = 2;
    while (powmod64(z, (p - 1) / 2, p) != p - 1) z++;
    uint32_t m = s;
    uint64_t c = powmod64(z, q, p), t = powmod64(n, q, p), r = powmod64(n, (q + 1) / 2, p);
    while (t != 1) {
        uint32_t i = 1; uint64_t tmp = mulmod64(t, t, p);
        while (tmp != 1) { tmp = mulmod64(tmp, tmp, p); i++; }
        uint64_t b = powmod64(c, 1ULL << (m - i - 1), p);
        m = i; c = mulmod64(b, b, p); t = mulmod64(t, c, p); r = mulmod64(r, b, p);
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

/* ---------- Relaties, Buckets & 1LP/2LP Union-Find Cycle-Graph ---------- */
typedef struct { uint32_t idx; uint16_t exp; } ExpPair;

typedef struct {
    mpz_t lhs;
    mpz_t extra;
    ExpPair *exps;
    uint32_t n_exps;
} Relation;

typedef struct {
    uint64_t key;      /* grote priem p (of 1 = wortel) */
    uint32_t parent;   /* slot-index van parent in vht[] (eigen slot als wortel) */
    uint8_t  used;
    Relation edge;     /* relatie op rand (key -- parent) als parent != eigen slot */
} VNode;

typedef struct { uint32_t *data; uint32_t cnt, cap; } Bucket;

static inline void bucket_push(Bucket *b, uint32_t entry) {
    if (__builtin_expect(b->cnt == b->cap, 0)) {
        b->cap *= 2;
        b->data = realloc(b->data, b->cap * sizeof(uint32_t));
    }
    b->data[b->cnt++] = entry;
}

static int32_t vht_find_or_insert(VNode *vht, uint64_t key, int *is_new) {
    uint32_t slot = (uint32_t)((key * 11400714819323198485ULL) >> (64 - VHT_BITS)) & VHT_MASK;
    for (uint32_t p = 0; p < 32; p++) {
        uint32_t s = (slot + p) & VHT_MASK;
        if (!vht[s].used) {
            vht[s].used = 1; vht[s].key = key; vht[s].parent = s;
            *is_new = 1;
            return (int32_t)s;
        }
        if (vht[s].key == key) {
            *is_new = 0;
            return (int32_t)s;
        }
    }
    return -1;
}

static int trace_path(const VNode *vht, uint32_t s, uint32_t *path, int max_len) {
    int len = 0;
    while (len < max_len) {
        path[len++] = s;
        if (vht[s].parent == s) return len;
        s = vht[s].parent;
    }
    return -1;
}

/* Voeg 1LP (p1=1, p2=lp) of 2LP (p1, p2) rand toe; bij cyclus -> volle relatie! */
static int add_graph_edge(VNode *vht, uint64_t p1, uint64_t p2,
                          const mpz_t lhs_val, const ExpPair *ebuf, uint32_t ne,
                          const mpz_t N, Relation *out_rel) {
    int new1 = 0, new2 = 0;
    int32_t s1 = vht_find_or_insert(vht, p1, &new1);
    int32_t s2 = vht_find_or_insert(vht, p2, &new2);
    if (s1 < 0 || s2 < 0) return 0;

    uint32_t pu[64], pv[64];
    int lu = trace_path(vht, (uint32_t)s1, pu, 64);
    int lv = trace_path(vht, (uint32_t)s2, pv, 64);
    if (lu < 0 || lv < 0) return 0;

    if (pu[lu - 1] != pv[lv - 1]) {
        /* Geen cyclus -> koppel bomen (wortel '1' blijft altijd wortel!) */
        uint32_t *flip_p = pv; int flip_l = lv; uint32_t attach = (uint32_t)s1;
        if (vht[pv[lv - 1]].key == 1 || (vht[pu[lu - 1]].key != 1 && lu < lv)) {
            flip_p = pu; flip_l = lu; attach = (uint32_t)s2;
        }
        /* Re-root flip_p[0] en hang onder attach */
        for (int j = flip_l - 1; j >= 1; j--) {
            uint32_t cur = flip_p[j], prev = flip_p[j - 1];
            vht[cur].parent = prev;
            vht[cur].edge   = vht[prev].edge; /* eigendom verplaatst */
        }
        uint32_t top = flip_p[0];
        vht[top].parent = attach;
        mpz_init_set(vht[top].edge.lhs, lhs_val);
        mpz_init_set_ui(vht[top].edge.extra, 1);
        vht[top].edge.n_exps = ne;
        vht[top].edge.exps = malloc(ne * sizeof(ExpPair));
        memcpy(vht[top].edge.exps, ebuf, ne * sizeof(ExpPair));
        return 0;
    }

    /* CYCLUS GEVONDEN! Vind LCA (laagste gemeenschappelijke voorouder) */
    int iu = lu - 1, iv = lv - 1;
    while (iu > 0 && iv > 0 && pu[iu - 1] == pv[iv - 1]) { iu--; iv--; }
    int cyc_edges = iu + iv + 1;
    if (cyc_edges > MAX_CYCLE) return 0;

    /* Combineer alle randen op de cyclus tot 1 exacte volle relatie! */
    mpz_init_set(out_rel->lhs, lhs_val);
    mpz_init_set_ui(out_rel->extra, 1);
    uint32_t tot_n = ne;
    for (int i = 0; i < iu; i++) tot_n += vht[pu[i]].edge.n_exps;
    for (int i = 0; i < iv; i++) tot_n += vht[pv[i]].edge.n_exps;

    out_rel->exps = malloc(tot_n * sizeof(ExpPair));
    memcpy(out_rel->exps, ebuf, ne * sizeof(ExpPair));
    uint32_t off = ne;

    for (int i = 0; i < iu; i++) {
        uint32_t nd = pu[i];
        mpz_mul(out_rel->lhs, out_rel->lhs, vht[nd].edge.lhs); mpz_mod(out_rel->lhs, out_rel->lhs, N);
        if (vht[nd].key > 1) { mpz_mul_ui(out_rel->extra, out_rel->extra, vht[nd].key); mpz_mod(out_rel->extra, out_rel->extra, N); }
        memcpy(out_rel->exps + off, vht[nd].edge.exps, vht[nd].edge.n_exps * sizeof(ExpPair));
        off += vht[nd].edge.n_exps;
    }
    for (int i = 0; i < iv; i++) {
        uint32_t nd = pv[i];
        mpz_mul(out_rel->lhs, out_rel->lhs, vht[nd].edge.lhs); mpz_mod(out_rel->lhs, out_rel->lhs, N);
        if (vht[nd].key > 1) { mpz_mul_ui(out_rel->extra, out_rel->extra, vht[nd].key); mpz_mod(out_rel->extra, out_rel->extra, N); }
        memcpy(out_rel->exps + off, vht[nd].edge.exps, vht[nd].edge.n_exps * sizeof(ExpPair));
        off += vht[nd].edge.n_exps;
    }
    uint64_t lca_key = vht[pu[iu]].key;
    if (lca_key > 1) { mpz_mul_ui(out_rel->extra, out_rel->extra, lca_key); mpz_mod(out_rel->extra, out_rel->extra, N); }
    out_rel->n_exps = tot_n;
    return 1;
}

/* ---------- Singleton-SGE Pruning + Parallelle 64-bit GF(2) Gauss ---------- */
static int solve_and_extract(const mpz_t N, Relation *rels, int n_rels,
                             const uint32_t *fb, int fb_len, mpz_t fac1, mpz_t fac2) {
    /* Stap 1: Singleton Pruning (verwijder rijen met unieke priemkolommen!) */
    uint8_t *active = malloc(n_rels);
    memset(active, 1, n_rels);
    uint32_t *col_wt = calloc(fb_len, sizeof(uint32_t));
    /* Bouw compacte odd-kolomlijsten per rij */
    uint8_t *parity_tmp = calloc(fb_len, 1);
    uint32_t **row_cols = malloc(n_rels * sizeof(uint32_t *));
    uint32_t  *row_len  = calloc(n_rels, sizeof(uint32_t));
    for (int r = 0; r < n_rels; r++) {
        for (uint32_t k = 0; k < rels[r].n_exps; k++)
            if (rels[r].exps[k].exp & 1) parity_tmp[rels[r].exps[k].idx] ^= 1;
        uint32_t cnt = 0;
        for (uint32_t k = 0; k < rels[r].n_exps; k++)
            if (parity_tmp[rels[r].exps[k].idx] == 1) { cnt++; parity_tmp[rels[r].exps[k].idx] = 2; }
        row_cols[r] = malloc((cnt ? cnt : 1) * sizeof(uint32_t));
        uint32_t p = 0;
        for (uint32_t k = 0; k < rels[r].n_exps; k++) {
            uint32_t c = rels[r].exps[k].idx;
            if (parity_tmp[c] == 2) { row_cols[r][p++] = c; col_wt[c]++; parity_tmp[c] = 0; }
        }
        row_len[r] = cnt;
    }
    free(parity_tmp);

    int changed = 1;
    while (changed) {
        changed = 0;
        for (int r = 0; r < n_rels; r++) {
            if (!active[r]) continue;
            int has_single = 0;
            for (uint32_t k = 0; k < row_len[r]; k++)
                if (col_wt[row_cols[r][k]] == 1) { has_single = 1; break; }
            if (has_single) {
                active[r] = 0; changed = 1;
                for (uint32_t k = 0; k < row_len[r]; k++) col_wt[row_cols[r][k]]--;
            }
        }
    }

    int *row_map = malloc(n_rels * sizeof(int));
    int m_rows = 0;
    for (int r = 0; r < n_rels; r++) if (active[r]) row_map[m_rows++] = r;
    int *col_map = malloc(fb_len * sizeof(int));
    int m_cols = 0;
    for (int c = 0; c < fb_len; c++) col_map[c] = (col_wt[c] > 0) ? m_cols++ : -1;

    printf("  Singleton-SGE snoei: %d x %d  ->  %d x %d (%.1fx kleinere matrix)\n",
           n_rels, fb_len, m_rows, m_cols,
           (double)n_rels * n_rels / (double)((size_t)m_rows * m_rows + 1));
    fflush(stdout);

    /* Stap 2: Gauss op de GETRANSPONEERDE matrix T (priemen x relaties).
       Nulruimte van T = combinaties van relaties met even exponenten.
       Geen 'hist' nodig -> halve geheugen; vrije kolommen + terugsubstitutie. */
    int R = m_rows, Cc = m_cols;
    int wT = (R + 63) / 64;
    uint64_t *T = calloc((size_t)Cc * wT, sizeof(uint64_t));
    int *pivcol = malloc((Cc > 0 ? Cc : 1) * sizeof(int));
    uint8_t *is_piv = calloc(R, 1);
    for (int r = 0; r < R; r++) {
        int orig = row_map[r];
        for (uint32_t k = 0; k < row_len[orig]; k++) {
            int cc = col_map[row_cols[orig][k]];
            T[(size_t)cc * wT + (r >> 6)] ^= (1ULL << (r & 63));
        }
    }
    printf("  Getransponeerde Gauss: %d x %d bits = %.0f MB\n", Cc, R, (double)Cc * wT * 8 / 1048576.0);
    fflush(stdout);

    int rank = 0;
    for (int j = 0; j < R && rank < Cc; j++) {
        int jw = j >> 6; uint64_t jb = 1ULL << (j & 63);
        int piv = -1;
        for (int i = rank; i < Cc; i++)
            if (T[(size_t)i * wT + jw] & jb) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rank) {
            uint64_t *a = &T[(size_t)rank * wT], *b = &T[(size_t)piv * wT];
            for (int w = jw; w < wT; w++) { uint64_t t = a[w]; a[w] = b[w]; b[w] = t; }
        }
        uint64_t *rp = &T[(size_t)rank * wT];
        #pragma omp parallel for schedule(static)
        for (int i = rank + 1; i < Cc; i++) {
            uint64_t *ri = &T[(size_t)i * wT];
            if (ri[jw] & jb)
                for (int w = jw; w < wT; w++) ri[w] ^= rp[w];
        }
        pivcol[rank] = j; is_piv[j] = 1;
        rank++;
    }
    printf("  rang = %d, vrije kolommen = %d\n", rank, R - rank);
    fflush(stdout);

    uint32_t *tot_e = calloc(fb_len, sizeof(uint32_t));
    uint64_t *xv = malloc(wT * sizeof(uint64_t));
    mpz_t X, Y, tmp, g; mpz_inits(X, Y, tmp, g, NULL);
    int found = 0, tried = 0;
    for (int f = 0; f < R && !found && tried < 64; f++) {
        if (is_piv[f]) continue;
        tried++;
        memset(xv, 0, wT * sizeof(uint64_t));
        xv[f >> 6] |= 1ULL << (f & 63);
        /* Terugsubstitutie: x[pivcol[i]] = parity(T[i] & x) voor i = rank-1 .. 0 */
        for (int i = rank - 1; i >= 0; i--) {
            uint64_t *ri = &T[(size_t)i * wT];
            uint64_t par = 0;
            int jw = pivcol[i] >> 6;
            for (int w = jw; w < wT; w++) par ^= ri[w] & xv[w];
            if (__builtin_parityll(par)) xv[pivcol[i] >> 6] ^= 1ULL << (pivcol[i] & 63);
        }
        memset(tot_e, 0, fb_len * sizeof(uint32_t));
        mpz_set_ui(X, 1); mpz_set_ui(Y, 1);
        for (int idx = 0; idx < R; idx++) {
            if (xv[idx >> 6] & (1ULL << (idx & 63))) {
                int orig = row_map[idx];
                mpz_mul(X, X, rels[orig].lhs);   mpz_mod(X, X, N);
                mpz_mul(Y, Y, rels[orig].extra); mpz_mod(Y, Y, N);
                for (uint32_t k = 0; k < rels[orig].n_exps; k++)
                    tot_e[rels[orig].exps[k].idx] += rels[orig].exps[k].exp;
            }
        }
        int odd = 0;
        for (int i = 0; i < fb_len; i++) if (tot_e[i] & 1) { odd = 1; break; }
        if (odd) { printf("  (waarschuwing: afhankelijkheid %d niet even -> overgeslagen)\n", f); continue; }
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
    free(T); free(pivcol); free(is_piv); free(xv);
    mpz_clears(X, Y, tmp, g, NULL);
    for (int r = 0; r < n_rels; r++) free(row_cols[r]);
    free(row_cols); free(row_len); free(active); free(col_wt);
    free(row_map); free(col_map); free(tot_e);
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

static uint32_t g_B = 0, g_M = 0; static double g_slack = 0; static uint64_t g_lp = 0, g_lp2 = 0;

/* ---------- Hoofdmotor v3: 2LP + Bucket-Sieve + Zero-Div Granlund-Montgomery ---------- */
static void ultimate_siqs_v3(const mpz_t N) {
    double t_start = omp_get_wtime();
    int digits = (int)mpz_sizeinbase(N, 10);
    uint32_t k = choose_spectral_k(N);
    mpz_t kN; mpz_init(kN); mpz_mul_ui(kN, N, k);

    /* Strakke 2LP-parameters: veel kleinere FB nodig dan bij 1LP! */
    uint32_t B, M; double slack; uint64_t lp_max, lp2_max;
    if      (digits <= 34) { B = 3500;   M = 32768;   slack = 23.0; lp_max = 300000ULL;   lp2_max = 200000000ULL; }
    else if (digits <= 44) { B = 10000;  M = 65536;   slack = 25.0; lp_max = 1200000ULL;  lp2_max = 20000000000ULL; }
    else if (digits <= 58) { B = 30000;  M = 131072;  slack = 29.0; lp_max = 4000000ULL;  lp2_max = 1000000000000ULL; }
    else if (digits <= 74) { B = 85000;  M = 262144;  slack = 34.0; lp_max = 15000000ULL; lp2_max = 40000000000000ULL; }
    else if (digits <= 88) { B = 200000; M = 524288;  slack = 37.5; lp_max = 35000000ULL; lp2_max = 300000000000000ULL; }
    else                   { B = 450000; M = 1048576; slack = 41.0; lp_max = 80000000ULL; lp2_max = 1500000000000000ULL; }
    /* Optionele overrides: argv[2]=B argv[3]=M argv[4]=slack argv[5]=lp_max argv[6]=lp2_max */
    if (g_B) B = g_B;
    if (g_M) M = g_M;
    if (g_slack > 0) slack = g_slack;
    if (g_lp) lp_max = g_lp;
    if (g_lp2) lp2_max = g_lp2;
    /* Veiligheid: cofactor < B^3 garandeert max 2 priemfactoren na trial division */
    { double b3 = (double)B * B * B; if ((double)lp2_max >= b3) lp2_max = (uint64_t)(b3 * 0.99); }
    if (lp_max <= B) lp_max = (uint64_t)B * 50;

    uint32_t SIEVE_LEN = 2U * M;
    uint32_t NUM_TILES = SIEVE_LEN >> TILE_BITS;

    uint32_t np = 0, *all_p = sieve_primes(B, &np);
    uint32_t *fb     = malloc((np + 2) * sizeof(uint32_t));
    uint32_t *tmem   = malloc((np + 2) * sizeof(uint32_t));
    uint8_t  *logp   = malloc((np + 2) * sizeof(uint8_t));
    uint32_t *pinv32 = malloc((np + 2) * sizeof(uint32_t));
    uint32_t *plim32 = malloc((np + 2) * sizeof(uint32_t));

    int fb_len = 0;
    fb[fb_len]=0; tmem[fb_len]=0; logp[fb_len]=0; pinv32[fb_len]=0; plim32[fb_len]=0; fb_len++;
    fb[fb_len]=2; tmem[fb_len]=1; logp[fb_len]=(uint8_t)round(LOG_SCALE); pinv32[fb_len]=0; plim32[fb_len]=0; fb_len++;
    for (uint32_t i = 1; i < np; i++) {
        uint32_t p = all_p[i];
        int leg = legendre_ui(kN, p);
        if (leg == 1 || leg == 0) {
            fb[fb_len]   = p;
            tmem[fb_len] = (leg == 0) ? 0 : tonelli_shanks(mpz_fdiv_ui(kN, p), p);
            logp[fb_len] = (uint8_t)round(log2((double)p) * LOG_SCALE);
            /* Granlund-Montgomery 32-bit inverse (Newton-stappen, exact voor oneven p!) */
            uint32_t inv = p;
            for (int z = 0; z < 4; z++) inv *= (2U - p * inv);
            pinv32[fb_len] = inv;
            plim32[fb_len] = 0xFFFFFFFFU / p;
            fb_len++;
        }
    }
    free(all_p);

    int small_start = 2;
    while (small_start < fb_len && fb[small_start] < SMALL_SKIP) small_start++;
    int small_end = small_start;
    while (small_end < fb_len && fb[small_end] <= SMALL_LIM) small_end++;

    double log2_A_target = 0.5 * (mpz_sizeinbase(kN, 2) + 1.0) - log2((double)M);
    int s = 3;
    while (s < MAX_S - 1 && pow(2.0, log2_A_target / s) > B * 0.16) s++;
    while (s > 3 && pow(2.0, log2_A_target / s) < 250.0) s--;
    double q_target = pow(2.0, log2_A_target / s);

    int q_center = small_start;
    while (q_center < fb_len - 1 && fb[q_center] < (uint32_t)q_target) q_center++;
    int q_lo = q_center - 100; if (q_lo < small_start) q_lo = small_start;
    int q_hi = q_center + 100; if (q_hi >= fb_len) q_hi = fb_len - 1;

    /* Drempel: compenseer de overgeslagen priemen < 31 */
    double skip_avg_bits = 1.5;
    for (int i = 2; i < small_start; i++) skip_avg_bits += 2.0 * log2((double)fb[i]) / fb[i];
    double thresh_bits = 0.5 * mpz_sizeinbase(kN, 2) + log2((double)M) - 0.5 - slack - skip_avg_bits;
    int thresh_scaled = (int)round(thresh_bits * LOG_SCALE);
    if (thresh_scaled < 1) thresh_scaled = 1;
    uint8_t tile_init = (thresh_scaled < 128) ? (uint8_t)(128 - thresh_scaled) : 0;
    int use_swar = (thresh_scaled < 128);

    int need = fb_len + 48;
    Relation *rels = malloc((need + 256) * sizeof(Relation));
    VNode *vht = calloc(VHT_SIZE, sizeof(VNode));
    int n_rels = 0, n_full = 0, n_cyc = 0, n_e1 = 0, n_e2 = 0, n_drop = 0;
    uint64_t total_polys = 0;

    printf("=== ULTIMATE SIQS v3 (2LP CYCLE-GRAPH + BUCKET-SIEVE + GM ZERO-DIV, %d threads) ===\n",
           omp_get_max_threads());
    printf("N = %d cijfers | k* = %u | B = %u | |FB| = %d (small=%d, bucket=%d) | M = %u (%u tiles) | s = %d\n",
           digits, k, B, fb_len, small_end - small_start, fb_len - small_end, M, NUM_TILES, s);
    printf("lp_max = %llu | lp2_max = %.3g | slack = %.1f bits\n",
           (unsigned long long)lp_max, (double)lp2_max, slack);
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
            buckets[t].cap = 16384; buckets[t].cnt = 0;
            buckets[t].data = malloc(buckets[t].cap * sizeof(uint32_t));
        }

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

                /* 1) Buckets vullen voor p > 16384 */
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
                memcpy(cur1 + small_start, soln1 + small_start, (small_end - small_start) * sizeof(uint32_t));
                memcpy(cur2 + small_start, soln2 + small_start, (small_end - small_start) * sizeof(uint32_t));

                /* 2) Tiles */
                for (uint32_t t = 0; t < NUM_TILES; t++) {
                    memset(tile, tile_init, TILE_SIZE);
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
                    uint32_t *bdata = buckets[t].data;
                    uint32_t bcnt = buckets[t].cnt;
                    for (uint32_t k_b = 0; k_b < bcnt; k_b++) {
                        uint32_t e = bdata[k_b];
                        tile[e & TILE_MASK] += logp[e >> TILE_BITS];
                    }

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

                    for (uint32_t k_b = 0; k_b < bcnt; k_b++) {
                        uint32_t e = bdata[k_b];
                        int32_t slot = hit_slot[e & TILE_MASK];
                        if (slot >= 0 && hit_large_cnt[slot] < MAX_LARGE)
                            hit_large[slot][hit_large_cnt[slot]++] = e >> TILE_BITS;
                    }

                    for (int h = 0; h < n_hits; h++) {
                        uint32_t idx_p = hit_pos[h];
                        hit_slot[idx_p] = -1;
                        uint32_t u = (t << TILE_BITS) + idx_p;
                        int64_t x = (int64_t)u - (int64_t)M;

                        mpz_mul_si(Qval, A, x);
                        mpz_addmul_ui(Qval, B_cur, 2);
                        mpz_mul_si(Qval, Qval, x);
                        mpz_add(Qval, Qval, C);
                        if (mpz_sgn(Qval) == 0) continue;

                        uint32_t ne = 0;
                        if (mpz_sgn(Qval) < 0) { mpz_neg(rem, Qval); exp_buf[ne++] = (ExpPair){0, 1}; }
                        else                    mpz_set(rem, Qval);
                        for (int j = 0; j < s; j++) exp_buf[ne++] = (ExpPair){(uint32_t)q_idx[j], 1};

                        unsigned long e2 = mpz_scan1(rem, 0);
                        if (e2 > 0) { mpz_tdiv_q_2exp(rem, rem, e2); exp_buf[ne++] = (ExpPair){1, (uint16_t)e2}; }

                        for (int i = 2; i < small_start; i++)
                            divide_out(rem, fb[i], (uint32_t)i, exp_buf, &ne);
                        for (int j = 0; j < s; j++)
                            divide_out(rem, fb[q_idx[j]], (uint32_t)q_idx[j], exp_buf, &ne);

                        /* Kleine priemen: Granlund-Montgomery wortelcheck, NUL delingen:
                           p | (u - r)  <=>  ((u - r) * pinv) <= plim   (mod 2^32, oneven p) */
                        for (int i = small_start; i < small_end; i++) {
                            if (is_q[i]) continue;
                            uint32_t d1 = u - soln1[i], d2 = u - soln2[i];   /* wrap mod 2^32 is OK */
                            if (d1 * pinv32[i] > plim32[i] && d2 * pinv32[i] > plim32[i]) continue;
                            divide_out(rem, fb[i], (uint32_t)i, exp_buf, &ne);
                        }
                        for (uint32_t c = 0; c < hit_large_cnt[h] && mpz_cmp_ui(rem, 1) > 0; c++) {
                            uint32_t i = hit_large[h][c];
                            divide_out(rem, fb[i], i, exp_buf, &ne);
                        }

                        /* Cofactor-classificatie: full / 1LP / 2LP */
                        int kind = 0; uint64_t lp1 = 1, lp2 = 1;
                        if (mpz_cmp_ui(rem, 1) == 0) kind = 1;
                        else if (mpz_fits_ulong_p(rem)) {
                            uint64_t cf = mpz_get_ui(rem);
                            if (cf <= B) continue;               /* kan niet (alle FB-priemen eruit) */
                            if (cf < lp_max) { kind = 2; lp2 = cf; }
                            else if (cf < lp2_max && cf > (uint64_t)B * B) {
                                if (is_prime_64(cf)) continue;    /* te grote priem */
                                uint64_t f = brent_rho_64(cf);
                                if (f <= 1 || f >= cf) continue;
                                uint64_t g2 = cf / f;
                                if (f > g2) { uint64_t tq = f; f = g2; g2 = tq; }
                                if (f <= B || g2 >= lp_max) continue;
                                kind = 3; lp1 = f; lp2 = g2;
                            } else continue;
                        } else continue;

                        mpz_mul_si(lhs_val, A, x);
                        mpz_add(lhs_val, lhs_val, B_cur);
                        mpz_mod(lhs_val, lhs_val, N);

                        #pragma omp critical
                        {
                            if (n_rels < need) {
                                if (kind == 1) {
                                    Relation *R = &rels[n_rels];
                                    mpz_init_set(R->lhs, lhs_val);
                                    mpz_init_set_ui(R->extra, 1);
                                    R->n_exps = ne;
                                    R->exps = malloc(ne * sizeof(ExpPair));
                                    memcpy(R->exps, exp_buf, ne * sizeof(ExpPair));
                                    n_rels++; n_full++;
                                } else {
                                    Relation out;
                                    if (lp1 == lp2) { /* p^2 cofactor: kwadraat, direct volle relatie */
                                        Relation *R = &rels[n_rels];
                                        mpz_init_set(R->lhs, lhs_val);
                                        mpz_init_set_ui(R->extra, (unsigned long)lp1);
                                        R->n_exps = ne;
                                        R->exps = malloc(ne * sizeof(ExpPair));
                                        memcpy(R->exps, exp_buf, ne * sizeof(ExpPair));
                                        n_rels++; n_full++;
                                    } else if (add_graph_edge(vht, lp1, lp2, lhs_val, exp_buf, ne, N, &out)) {
                                        rels[n_rels] = out;
                                        n_rels++; n_cyc++;
                                        if (kind == 2) n_e1++; else n_e2++;
                                    } else {
                                        if (kind == 2) n_e1++; else n_e2++;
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
                    int nr, nf, nc, e1, e2c; uint64_t tp;
                    #pragma omp critical
                    { nr = n_rels; nf = n_full; nc = n_cyc; e1 = n_e1; e2c = n_e2; tp = total_polys; }
                    printf("\r  [%6.0fs] relaties %d/%d (full %d, cycli %d) | randen 1LP %d, 2LP %d | polys %llu   ",
                           now - t_start, nr, need, nf, nc, e1, e2c, (unsigned long long)tp);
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
    (void)n_drop;

    double t_sieve = omp_get_wtime() - t_start;
    printf("\nZeven klaar: %d relaties (%d full + %d uit cycli) | randen: 1LP %d, 2LP %d | %llu polynomen | %.1fs\n",
           n_rels, n_full, n_cyc, n_e1, n_e2, (unsigned long long)total_polys, t_sieve);
    printf("Lineaire algebra: %d x %d GF(2)-matrix ...\n", n_rels, fb_len);
    fflush(stdout);

    {   /* Vangnet: dump alle relaties + factorbasis naar schijf */
        char fn[64]; snprintf(fn, sizeof fn, "rels_%dd.txt", digits);
        FILE *fo = fopen(fn, "w");
        if (fo) {
            gmp_fprintf(fo, "N %Zd\nk %u\nfb %d\n", N, k, fb_len);
            for (int i = 0; i < fb_len; i++) fprintf(fo, "%u%c", fb[i], (i % 32 == 31 || i == fb_len - 1) ? '\n' : ' ');
            fprintf(fo, "rels %d\n", n_rels);
            for (int r = 0; r < n_rels; r++) {
                gmp_fprintf(fo, "%Zx %Zx %u", rels[r].lhs, rels[r].extra, rels[r].n_exps);
                for (uint32_t e = 0; e < rels[r].n_exps; e++) fprintf(fo, " %u:%u", rels[r].exps[e].idx, rels[r].exps[e].exp);
                fputc('\n', fo);
            }
            fclose(fo);
            printf("Relaties gedumpt naar %s\n", fn); fflush(stdout);
        }
    }
    mpz_t f1, f2; mpz_inits(f1, f2, NULL);
    int ok = solve_and_extract(N, rels, n_rels, fb, fb_len, f1, f2);
    double t_total = omp_get_wtime() - t_start;
    if (ok) {
        mpz_t chk; mpz_init(chk); mpz_mul(chk, f1, f2);
        gmp_printf("\nFACTOR GEVONDEN (%.1fs totaal):\n  p = %Zd\n  q = %Zd\n  p*q == N: %s\n",
                   t_total, f1, f2, mpz_cmp(chk, N) == 0 ? "ja" : "NEE!");
        mpz_clear(chk);
    } else {
        printf("\nGeen niet-triviale factor (%.1fs). Herstart geeft andere polynomen.\n", t_total);
    }

    for (int i = 0; i < n_rels; i++) { mpz_clears(rels[i].lhs, rels[i].extra, NULL); free(rels[i].exps); }
    for (uint32_t i = 0; i < VHT_SIZE; i++) if (vht[i].used && vht[i].parent != i) {
        mpz_clears(vht[i].edge.lhs, vht[i].edge.extra, NULL); free(vht[i].edge.exps);
    }
    free(rels); free(vht); free(fb); free(tmem); free(logp); free(pinv32); free(plim32);
    mpz_clears(f1, f2, kN, NULL);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "Gebruik: %s <N> [B] [M] [slack] [lp_max] [lp2_max]\n", argv[0]); return 1; }
    mpz_t N; mpz_init(N);
    if (mpz_set_str(N, argv[1], 10) != 0 || mpz_cmp_ui(N, 4) < 0) { fprintf(stderr, "Ongeldig getal.\n"); return 1; }
    if (argc > 2) g_B = (uint32_t)strtoul(argv[2], NULL, 10);
    if (argc > 3) g_M = (uint32_t)strtoul(argv[3], NULL, 10);
    if (argc > 4) g_slack = strtod(argv[4], NULL);
    if (argc > 5) g_lp = strtoull(argv[5], NULL, 10);
    if (argc > 6) g_lp2 = strtoull(argv[6], NULL, 10);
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

    ultimate_siqs_v3(N);
    mpz_clear(N);
    return 0;
}
