/* Ronde 26, idee 9: venstertellingen van oneven semipriemen p<q en van oneven priemen op [LO, HI) voor vensters H (gesegmenteerde Ω-zeef als r25_07).
   Uitvoer: regels "SEMI H c0 c1 ..." en "PRIEM H c0 c1 ..." (vensters [LO + jH, LO + (j+1)H)).
   gcc -O2 -o code/r26_09_langedracht code/r26_09_langedracht.c -lm ; ./code/r26_09_langedracht LO HI H1 H2 ... */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
int main(int argc, char **argv){
  uint64_t LO = strtoull(argv[1], 0, 10), HI = strtoull(argv[2], 0, 10); int nH = argc - 3; uint64_t H[32]; for (int i = 0; i < nH; i++) H[i] = strtoull(argv[3 + i], 0, 10);
  clock_t t0 = clock();
  uint64_t SEG = 1ULL << 22, sq = (uint64_t)sqrt((double)HI) + 2;
  uint8_t *small = calloc(sq + 1, 1); int np = 0;
  for (uint64_t i = 2; i <= sq; i++){ if (small[i]) continue; np++; for (uint64_t j = i * i; j <= sq; j += i) small[j] = 1; }
  uint32_t *P = malloc(sizeof(uint32_t) * np); float *LP = malloc(sizeof(float) * np); int k = 0;
  for (uint64_t i = 2; i <= sq; i++) if (!small[i]){ P[k] = (uint32_t)i; LP[k] = (float)log((double)i); k++; }
  uint8_t *cnt = malloc(SEG); float *lg = malloc(sizeof(float) * SEG);
  uint32_t **CS = malloc(sizeof(uint32_t*) * nH), **CP = malloc(sizeof(uint32_t*) * nH); uint64_t NW[32];
  for (int i = 0; i < nH; i++){ NW[i] = (HI - LO) / H[i]; CS[i] = calloc(NW[i], 4); CP[i] = calloc(NW[i], 4); }
  uint64_t L0 = LO | 1;
  for (uint64_t L = L0; L < HI; L += 2 * SEG){
    uint64_t R = L + 2 * SEG - 2; if (R >= HI) R = HI - 1; if ((R & 1) == 0) R--;
    uint64_t n_in = (R - L) / 2 + 1;
    memset(cnt, 0, n_in); memset(lg, 0, sizeof(float) * n_in);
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
      uint64_t n = L + 2 * i; if (n < 3) continue;
      int om = cnt[i]; double ln_n = log((double)n);
      if (lg[i] < ln_n - 1.0) om++;
      int semi = 0, pr = 0;
      if (om == 1) pr = 1;
      else if (om == 2){ semi = 1; if (cnt[i] == 2){ uint64_t r = (uint64_t)sqrt((double)n); while (r * r > n) r--; while ((r + 1) * (r + 1) <= n) r++; if (r * r == n) semi = 0; } }
      if (!semi && !pr) continue;
      for (int h = 0; h < nH; h++){ uint64_t w = (n - LO) / H[h]; if (w < NW[h]){ if (semi) CS[h][w]++; else CP[h][w]++; } }
    }
  }
  printf("LO %llu HI %llu tijd %.1f\n", (unsigned long long)LO, (unsigned long long)HI, (double)(clock() - t0) / CLOCKS_PER_SEC);
  for (int h = 0; h < nH; h++){
    printf("SEMI %llu", (unsigned long long)H[h]); for (uint64_t w = 0; w < NW[h]; w++) printf(" %u", CS[h][w]); printf("\n");
    printf("PRIEM %llu", (unsigned long long)H[h]); for (uint64_t w = 0; w < NW[h]; w++) printf(" %u", CP[h][w]); printf("\n");
  }
  return 0;
}
