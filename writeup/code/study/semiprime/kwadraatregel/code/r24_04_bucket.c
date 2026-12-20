/* Ronde 24, idee 4: bucket-zeef voor grote priemen tegen de directe byte-zeef (siqs_sieve.c).
   Synthetische factorbasis (echte priemen, willekeurige wortels, per polynoom een willekeurige wortelupdate), zeefinterval [0, 2M).
   Methode D: direct, alle priemen over het hele interval (= sieve_block).
   Methode B: blokken van BLK bytes; priemen < PSPLIT direct per blok (lopende wijzer per priem), priemen >= PSPLIT via buckets:
              een pas over alle grote priemen vult per blok een lijst (offset, log), dan per blok memset + kleine priemen + bucket-entries.
   Gebruik: ./r24_04_bucket F M npoly seed [BLK] [PSPLIT] [HALF=1: houd ~helft van de priemen (kwadraatresten) zodat pmax klopt]   -> regels met ms/polynoom en controlesom. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9*t.tv_nsec; }
static uint64_t rs = 88172645463325252ULL;
static uint64_t rnd(void){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
int main(int argc, char **argv){
    int F = atoi(argv[1]); int M = atoi(argv[2]); int NP = atoi(argv[3]); rs ^= (uint64_t)atoi(argv[4]) * 0x9E3779B97F4A7C15ULL;
    int BLK = argc > 5 ? atoi(argv[5]) : 65536; int PSPLIT = argc > 6 ? atoi(argv[6]) : 16384; int HALF = argc > 7 ? atoi(argv[7]) : 1;
    int L = 2*M;
    /* priemen */
    int lim = (int)((HALF ? 2 : 1) * F * (log(2.0*F) + log(log(2.0*F)) + 2)) + 100; char *sv = calloc(lim + 1, 1);
    int32_t *pr = malloc(sizeof(int32_t)*F); uint8_t *lg = malloc(F); int n = 0;
    for (int i = 3; i <= lim && n < F; i += 2){ if (sv[i]) continue; for (long j = (long)i*i; j <= lim; j += 2*i) sv[j] = 1; if (HALF && i > 3 && (rnd() & 1)) continue; /* ~helft is kwadraatrest, zoals de echte factorbasis */ pr[n] = i; lg[n] = (uint8_t)lround(log2(i)); n++; }
    F = n; int pmax = pr[F-1];
    int32_t *r1 = malloc(4*F), *r2 = malloc(4*F), *dl = malloc(4*F);
    for (int i = 0; i < F; i++){ r1[i] = rnd() % pr[i]; r2[i] = rnd() % pr[i]; dl[i] = rnd() % pr[i]; }
    uint8_t *S1 = malloc(L), *S2 = malloc(L);
    int nsplit = 0; while (nsplit < F && pr[nsplit] < PSPLIT) nsplit++;
    int nblk = (L + BLK - 1)/BLK;
    /* bucketgeheugen: verwachte treffers per blok */
    double exp_hits = 0; for (int i = nsplit; i < F; i++) exp_hits += 2.0*BLK/pr[i];
    int cap = (int)(exp_hits*1.5) + 1024;
    uint32_t *bk = malloc(sizeof(uint32_t)*(size_t)cap*nblk); int *bc = calloc(nblk, sizeof(int));
    int32_t *nx1 = malloc(4*F), *nx2 = malloc(4*F);
    double tD = 0, tB = 0, tBfill = 0; uint64_t ck1 = 0, ck2 = 0; int init = 128 - 60;
    for (int it = 0; it < NP; it++){
        /* wortelupdate (Gray-code-achtig) */
        for (int i = 0; i < F; i++){ int p = pr[i]; r1[i] += dl[i]; if (r1[i] >= p) r1[i] -= p; r2[i] += dl[i]; if (r2[i] >= p) r2[i] -= p; }
        /* D: direct */
        double t0 = now();
        memset(S1, init, L);
        for (int i = 1; i < F; i++){ int p = pr[i]; uint8_t l = lg[i]; uint8_t *end = S1 + L;
            for (uint8_t *q = S1 + r1[i]; q < end; q += p) *q += l;
            if (r2[i] != r1[i]) for (uint8_t *q = S1 + r2[i]; q < end; q += p) *q += l; }
        double t1 = now(); tD += t1 - t0;
        /* B: buckets vullen */
        memset(bc, 0, sizeof(int)*nblk);
        for (int i = nsplit; i < F; i++){ int p = pr[i]; uint32_t l = lg[i];
            for (int pos = r1[i]; pos < L; pos += p){ int b = pos / BLK; bk[(size_t)b*cap + bc[b]++] = ((uint32_t)(pos - b*BLK) << 8) | l; }
            if (r2[i] != r1[i]) for (int pos = r2[i]; pos < L; pos += p){ int b = pos / BLK; bk[(size_t)b*cap + bc[b]++] = ((uint32_t)(pos - b*BLK) << 8) | l; } }
        double t2 = now(); tBfill += t2 - t1;
        for (int i = 1; i < nsplit; i++){ nx1[i] = r1[i]; nx2[i] = r2[i]; }
        for (int b = 0; b < nblk; b++){
            uint8_t *blk = S2 + (size_t)b*BLK; int blen = (b == nblk-1) ? L - b*BLK : BLK; memset(blk, init, blen);
            for (int i = 1; i < nsplit; i++){ int p = pr[i]; uint8_t l = lg[i]; int pos = nx1[i] - b*BLK; /* nx1 is absolute volgende positie */
                for (; pos < blen; pos += p) blk[pos] += l; nx1[i] = pos + b*BLK;
                if (r2[i] != r1[i]){ pos = nx2[i] - b*BLK; for (; pos < blen; pos += p) blk[pos] += l; nx2[i] = pos + b*BLK; } }
            uint32_t *e = bk + (size_t)b*cap; int nb = bc[b];
            for (int k = 0; k < nb; k++) blk[e[k] >> 8] += (uint8_t)(e[k] & 0xff);
        }
        double t3 = now(); tB += t3 - t1;
        if (it == 0){ for (int j = 0; j < L; j++){ ck1 = ck1*1000003 + S1[j]; ck2 = ck2*1000003 + S2[j]; } }
    }
    long tot_hits = 0; for (int b = 0; b < nblk; b++) tot_hits += bc[b];
    printf("F=%d pmax=%d M=%d L=%d BLK=%d PSPLIT=%d (kleine priemen %d, grote %d; bucket-entries per polynoom %ld, cap %d/blok, %d blokken)\n", F, pmax, M, L, BLK, PSPLIT, nsplit, F - nsplit, tot_hits, cap, nblk);
    printf("controlesom direct %llu bucket %llu %s\n", (unsigned long long)ck1, (unsigned long long)ck2, ck1 == ck2 ? "GELIJK" : "ONGELIJK");
    printf("direct: %.3f ms/polynoom = %.2f Mpos/s ; bucket: %.3f ms/polynoom (vullen %.3f + blokken %.3f) = %.2f Mpos/s ; winst %.2fx\n",
           1e3*tD/NP, L*NP/tD/1e6, 1e3*tB/NP, 1e3*tBfill/NP, 1e3*(tB - tBfill)/NP, L*NP/tB/1e6, tD/tB);
    return 0;
}
