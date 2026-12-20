/* Ronde 28, idee 8: hazards van hogere orde voor de gatverdeling van oneven semipriemen p<q op [LO, X).
   Voor elke semipriem m (klasse r = m mod 30) en j = 1..JMAX: is m+2j semipriem (bit), en e = aantal lege posities direct vóór j
   (m+2(j-1), ..., leeg); tel den[r][j][min(e,EMAX)] en num[...] (bit gezet). Daarnaast conditionering op het vorige gat (klasse c:
   0: g<=4, 1: 6..12, 2: >=14): den2[r][c][j], num2[r][c][j]. Plus de gatenhistogram per klasse (zoals 27.8).
   gcc -O2 -o code/r28_08_markov2 code/r28_08_markov2.c -lm ; ./code/r28_08_markov2 LO X */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#define GMAX 100
#define JMAX 50
#define EMAX 8
static uint64_t hist[30][GMAX + 2], Ncl[30];
static uint64_t den[30][JMAX + 1][EMAX + 1], num[30][JMAX + 1][EMAX + 1];
static uint64_t den2[30][3][JMAX + 1], num2[30][3][JMAX + 1], Ncl2[30][3];
int main(int argc, char **argv){
  uint64_t LO = strtoull(argv[1], 0, 10), X = strtoull(argv[2], 0, 10);
  uint64_t SEG = 1ULL << 22; clock_t t0 = clock();
  uint64_t sq = (uint64_t)sqrt((double)X) + 2;
  uint8_t *small = calloc(sq + 1, 1); int np = 0;
  for (uint64_t i = 2; i <= sq; i++){ if (small[i]) continue; np++; for (uint64_t j = i * i; j <= sq; j += i) small[j] = 1; }
  uint32_t *P = malloc(sizeof(uint32_t) * np); float *LP = malloc(sizeof(float) * np); int k = 0;
  for (uint64_t i = 2; i <= sq; i++) if (!small[i]){ P[k] = (uint32_t)i; LP[k] = (float)log((double)i); k++; }
  uint8_t *cnt = malloc(SEG); float *lg = malloc(sizeof(float) * SEG);
  uint64_t nw = SEG / 64 + 4; uint64_t *W = calloc(nw + 2, sizeof(uint64_t));
  /* overloop: de laatste 64 posities van een segment kunnen hun j-venster niet vullen; we verwerken segmenten met overlap:
     eenvoudig: semipriemen in de laatste JMAX posities van een segment worden overgeslagen voor de hazards (verwaarloosbaar). */
  uint64_t prev = 0, gprev = 0; int prevr = -1;
  for (uint64_t L = LO | 1; L < X; L += 2 * SEG){
    uint64_t R = L + 2 * SEG - 2; if (R >= X) R = X - 1; if (!(R & 1)) R--;
    uint64_t n_in = (R - L) / 2 + 1;
    memset(cnt, 0, n_in); memset(lg, 0, sizeof(float) * n_in); memset(W, 0, (nw + 2) * sizeof(uint64_t));
    for (int j = 1; j < np; j++){
      uint64_t p = P[j]; if (p * p > R) break;
      uint64_t pk = p;
      while (pk <= R){
        uint64_t m = ((L + pk - 1) / pk) * pk; if ((m & 1) == 0) m += pk;
        for (uint64_t i = (m - L) / 2; i < n_in; i += pk){ cnt[i]++; lg[i] += LP[j]; }
        if (pk > R / p) break; pk *= p;
      }
    }
    for (uint64_t i = 0; i < n_in; i++){
      uint64_t n = L + 2 * i; int om = cnt[i]; double ln_n = log((double)n);
      if (lg[i] < ln_n - 1.0) om++;
      if (om != 2) continue;
      if (cnt[i] == 2){ uint64_t r = (uint64_t)sqrt((double)n); while (r * r > n) r--; while ((r + 1) * (r + 1) <= n) r++; if (r * r == n) continue; }
      W[i >> 6] |= 1ULL << (i & 63);
    }
    /* tweede pas: hazards en gaten */
    for (uint64_t i = 0; i < n_in; i++){
      if (!(W[i >> 6] & (1ULL << (i & 63)))) continue;
      uint64_t n = L + 2 * i; int rc = (int)(n % 30); Ncl[rc]++;
      int cprev = -1;
      if (prev){
        uint64_t g = n - prev; int b = (int)(g / 2); if (b > GMAX) b = GMAX + 1; hist[prevr][b]++;
        cprev = (g <= 4) ? 0 : (g <= 12 ? 1 : 2);
        gprev = g;
      }
      prev = n; prevr = rc;
      if (i + JMAX + 1 >= n_in) continue;   /* geen volledig venster */
      /* 64-bit venster vanaf positie i+1 */
      uint64_t w0 = (i + 1) >> 6, bs = (i + 1) & 63;
      uint64_t lo = W[w0], hi = W[w0 + 1];
      uint64_t win = bs ? ((lo >> bs) | (hi << (64 - bs))) : lo;   /* bit j-1 = positie i+j */
      if (cprev >= 0) Ncl2[rc][cprev]++;
      int e = 0;
      for (int j = 1; j <= JMAX; j++){
        int bit = (win >> (j - 1)) & 1; int ee = e > EMAX ? EMAX : e;
        den[rc][j][ee]++; if (bit) num[rc][j][ee]++;
        if (cprev >= 0){ den2[rc][cprev][j]++; if (bit) num2[rc][cprev][j]++; }
        if (bit) e = 0; else e++;
      }
    }
  }
  printf("LO %llu X %llu tijd %.1f\n", (unsigned long long)LO, (unsigned long long)X, (double)(clock() - t0) / CLOCKS_PER_SEC);
  for (int r = 1; r < 30; r += 2){
    if (!Ncl[r]) continue;
    printf("N %d %llu\n", r, (unsigned long long)Ncl[r]);
    printf("HIST %d", r); for (int b = 1; b <= GMAX + 1; b++) printf(" %llu", (unsigned long long)hist[r][b]); printf("\n");
    for (int j = 1; j <= JMAX; j++){ printf("HZ %d %d", r, j); for (int e = 0; e <= EMAX; e++) printf(" %llu %llu", (unsigned long long)den[r][j][e], (unsigned long long)num[r][j][e]); printf("\n"); }
    for (int c = 0; c < 3; c++){ printf("H2 %d %d %llu", r, c, (unsigned long long)Ncl2[r][c]); for (int j = 1; j <= JMAX; j++) printf(" %llu %llu", (unsigned long long)den2[r][c][j], (unsigned long long)num2[r][c][j]); printf("\n"); }
  }
  return 0;
}
