/* Ronde 26, idee 7: staart van de gatverdeling van oneven semipriemen p<q tot X (gesegmenteerde Ω ≤ 2-zeef zoals r25_07), per decade en per klasse m mod 3
   van het linker eindpunt; plus paarcorrelatie-tellingen #{m, m+2k beide semipriem} voor k = 1..100 per decade (64-bit woordpakking).
   gcc -O2 -o code/r26_07_gatstaart code/r26_07_gatstaart.c -lm ; ./code/r26_07_gatstaart 3000000000 > results/r26_07_raw.txt */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#define GMAX 200      /* gat-bins g/2 = 1..200 (g ≤ 400) */
#define KMAX 100      /* paren m, m+2k, k ≤ 100 */
static uint64_t hist[11][3][GMAX + 2];  /* [decade][prev mod 3][g/2] */
static uint64_t pairs[11][KMAX + 1];
static uint64_t nsemi_d[11], nodd_d[11];
int main(int argc, char **argv){
  uint64_t X = argc > 1 ? strtoull(argv[1], 0, 10) : 3000000000ULL;
  uint64_t SEG = 1ULL << 22;
  clock_t t0 = clock();
  uint64_t sq = (uint64_t)sqrt((double)X) + 2;
  uint8_t *small = calloc(sq + 1, 1); int np = 0;
  for (uint64_t i = 2; i <= sq; i++){ if (small[i]) continue; np++; for (uint64_t j = i * i; j <= sq; j += i) small[j] = 1; }
  uint32_t *P = malloc(sizeof(uint32_t) * np); float *LP = malloc(sizeof(float) * np); int k = 0;
  for (uint64_t i = 2; i <= sq; i++) if (!small[i]){ P[k] = (uint32_t)i; LP[k] = (float)log((double)i); k++; }
  uint8_t *cnt = malloc(SEG); float *lg = malloc(sizeof(float) * SEG);
  uint64_t nw = SEG / 64 + 4; uint64_t *W = calloc(nw, sizeof(uint64_t));
  uint64_t prev = 0;
  for (uint64_t L = 3; L <= X; L += 2 * SEG){
    uint64_t R = L + 2 * SEG - 2; if (R > X) R = X;
    uint64_t n_in = (R - L) / 2 + 1;
    memset(cnt, 0, n_in); memset(lg, 0, sizeof(float) * n_in); memset(W, 0, nw * sizeof(uint64_t));
    for (int j = 1; j < np; j++){
      uint64_t p = P[j]; if (p * p > R) break;
      uint64_t pk = p;
      while (pk <= R){
        uint64_t m = ((L + pk - 1) / pk) * pk; if ((m & 1) == 0) m += pk;
        uint64_t step = pk;
        for (uint64_t i = (m - L) / 2; i < n_in; i += step){ cnt[i]++; lg[i] += LP[j]; }
        if (pk > R / p) break; pk *= p;
      }
    }
    int dec = (int)floor(log10((double)L + 1.0));   /* decade van het segment (begin) */
    for (uint64_t i = 0; i < n_in; i++){
      uint64_t n = L + 2 * i; if (n < 9) continue;
      int om = cnt[i]; double ln_n = log((double)n);
      if (lg[i] < ln_n - 1.0) om++;
      if (om != 2) continue;
      if (cnt[i] == 2){ uint64_t r = (uint64_t)sqrt((double)n); while (r * r > n) r--; while ((r + 1) * (r + 1) <= n) r++; if (r * r == n) continue; }
      W[i >> 6] |= 1ULL << (i & 63);
      int d = (int)floor(log10((double)n)); nsemi_d[d]++;
      if (prev){ uint64_t g = n - prev; int b = (int)(g / 2); if (b > GMAX) b = GMAX + 1; int dp = (int)floor(log10((double)prev)); hist[dp][prev % 3][b]++; }
      prev = n;
    }
    nodd_d[dec] += n_in;
    /* paren binnen het segment */
    uint64_t nwords = (n_in + 63) / 64;
    for (int kk = 1; kk <= KMAX; kk++){
      int ws = kk >> 6, bs = kk & 63; uint64_t c = 0;
      for (uint64_t w = 0; w + ws + 1 < nwords; w++){
        uint64_t s = bs ? ((W[w + ws] >> bs) | (W[w + ws + 1] << (64 - bs))) : W[w + ws];
        c += __builtin_popcountll(W[w] & s);
      }
      pairs[dec][kk] += c;
    }
  }
  printf("X %llu tijd %.1f\n", (unsigned long long)X, (double)(clock() - t0) / CLOCKS_PER_SEC);
  for (int d = 0; d <= 10; d++){
    if (!nsemi_d[d]) continue;
    printf("DEC %d nsemi %llu nodd %llu\n", d, (unsigned long long)nsemi_d[d], (unsigned long long)nodd_d[d]);
    for (int c = 0; c < 3; c++){ printf("HIST %d %d", d, c); for (int b = 1; b <= GMAX + 1; b++) printf(" %llu", (unsigned long long)hist[d][c][b]); printf("\n"); }
    printf("PAIRS %d", d); for (int kk = 1; kk <= KMAX; kk++) printf(" %llu", (unsigned long long)pairs[d][kk]); printf("\n");
  }
  return 0;
}
