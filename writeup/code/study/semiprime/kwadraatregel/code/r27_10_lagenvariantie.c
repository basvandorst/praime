/* Ronde 27, idee 10: venstertellingen van oneven semipriemen p<q op [LO, HI) gesplitst naar kleinste priem p (lagen 3..97 apart, rest = p > 97),
   voor vensterlengtes H; uitvoer per H: n_vensters, en de momenten Σ c_i, Σ c_i t, Σ c_i t², Σ c_i c_j (i,j over 25 lagen + totaal) zodat Python
   kwadratisch gedetrende varianties en covarianties kan vormen.  gcc -O2 -o code/r27_10_lagenvariantie code/r27_10_lagenvariantie.c -lm ;
   ./code/r27_10_lagenvariantie LO HI H1 H2 ... */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#define NL 26   /* 24 lagen 3..97, index 24 = rest, index 25 = totaal */
static const int LAG[24] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
int main(int argc, char **argv){
  uint64_t LO = strtoull(argv[1], 0, 10), HI = strtoull(argv[2], 0, 10); int nH = argc - 3; uint64_t H[16]; for (int i = 0; i < nH; i++) H[i] = strtoull(argv[3 + i], 0, 10);
  clock_t t0 = clock();
  uint64_t SEG = 1ULL << 22, sq = (uint64_t)sqrt((double)HI) + 2;
  uint8_t *small = calloc(sq + 1, 1); int np = 0;
  for (uint64_t i = 2; i <= sq; i++){ if (small[i]) continue; np++; for (uint64_t j = i * i; j <= sq; j += i) small[j] = 1; }
  uint32_t *P = malloc(sizeof(uint32_t) * np); float *LP = malloc(sizeof(float) * np); int k = 0;
  for (uint64_t i = 2; i <= sq; i++) if (!small[i]){ P[k] = (uint32_t)i; LP[k] = (float)log((double)i); k++; }
  int lagidx[100]; for (int i = 0; i < 100; i++) lagidx[i] = 24; for (int i = 0; i < 24; i++) lagidx[LAG[i]] = i;
  uint8_t *cnt = malloc(SEG); float *lg = malloc(sizeof(float) * SEG); uint32_t *spf = malloc(sizeof(uint32_t) * SEG);
  /* per H: huidige vensterteller, momenten */
  uint32_t cur[16][NL]; uint64_t curw[16]; double S1[16][NL], St[16][NL], Stt[16][NL], S2[16][NL][NL], Stk[16][NL][5], Tk[16][9]; uint64_t nwin[16], NWT[16];
  memset(cur, 0, sizeof cur); memset(S1, 0, sizeof S1); memset(St, 0, sizeof St); memset(Stt, 0, sizeof Stt); memset(S2, 0, sizeof S2); memset(nwin, 0, sizeof nwin); memset(Stk, 0, sizeof Stk); memset(Tk, 0, sizeof Tk);
  for (int h = 0; h < nH; h++) NWT[h] = (HI - LO) / H[h];
  for (int h = 0; h < nH; h++) curw[h] = 0;
  for (uint64_t L = LO | 1; L < HI; L += 2 * SEG){
    uint64_t R = L + 2 * SEG - 2; if (R >= HI) R = HI - 1; if (!(R & 1)) R--;
    uint64_t n_in = (R - L) / 2 + 1;
    memset(cnt, 0, n_in); memset(lg, 0, sizeof(float) * n_in);
    for (int j = 1; j < np; j++){
      uint64_t p = P[j]; if (p * p > R) break;
      uint64_t pk = p;
      while (pk <= R){
        uint64_t m = ((L + pk - 1) / pk) * pk; if ((m & 1) == 0) m += pk;
        if (pk == p) for (uint64_t i = (m - L) / 2; i < n_in; i += pk){ if (!cnt[i]) spf[i] = (uint32_t)p; cnt[i]++; lg[i] += LP[j]; }
        else for (uint64_t i = (m - L) / 2; i < n_in; i += pk){ cnt[i]++; lg[i] += LP[j]; }
        if (pk > R / p) break; pk *= p;
      }
    }
    for (uint64_t i = 0; i < n_in; i++){
      uint64_t n = L + 2 * i; int om = cnt[i]; double ln_n = log((double)n);
      if (lg[i] < ln_n - 1.0) om++;
      /* vensterwissel afhandelen vóór het tellen van n */
      for (int h = 0; h < nH; h++){
        uint64_t w = (n - LO) / H[h];
        while (curw[h] < w){
          double t = (double)curw[h]; double ts = 2.0 * t / (double)(NWT[h] - 1) - 1.0;
          uint32_t tot = 0; for (int a = 0; a < 25; a++) tot += cur[h][a]; cur[h][25] = tot;
          { double pw = 1.0; for (int k = 0; k <= 8; k++){ Tk[h][k] += pw; pw *= ts; } }
          for (int a = 0; a < NL; a++){ double c = cur[h][a]; S1[h][a] += c; St[h][a] += c * t; Stt[h][a] += c * t * t; double pw = 1.0; for (int k = 0; k <= 4; k++){ Stk[h][a][k] += c * pw; pw *= ts; } for (int b = a; b < NL; b++) S2[h][a][b] += c * cur[h][b]; }
          nwin[h]++; curw[h]++; memset(cur[h], 0, sizeof cur[h]);
        }
      }
      if (om != 2) continue;
      if (cnt[i] == 2){ uint64_t r = (uint64_t)sqrt((double)n); while (r * r > n) r--; while ((r + 1) * (r + 1) <= n) r++; if (r * r == n) continue; }
      int li = (cnt[i] >= 1 && spf[i] < 100) ? lagidx[spf[i]] : 24;
      for (int h = 0; h < nH; h++) cur[h][li]++;
    }
  }
  printf("LO %llu HI %llu tijd %.1f\n", (unsigned long long)LO, (unsigned long long)HI, (double)(clock() - t0) / CLOCKS_PER_SEC);
  for (int h = 0; h < nH; h++){
    printf("H %llu nwin %llu\n", (unsigned long long)H[h], (unsigned long long)nwin[h]);
    printf("S1"); for (int a = 0; a < NL; a++) printf(" %.0f", S1[h][a]); printf("\n");
    printf("St"); for (int a = 0; a < NL; a++) printf(" %.6e", St[h][a]); printf("\n");
    printf("Stt"); for (int a = 0; a < NL; a++) printf(" %.6e", Stt[h][a]); printf("\n");
    printf("Tk"); for (int k = 0; k <= 8; k++) printf(" %.10e", Tk[h][k]); printf("\n");
    for (int a = 0; a < NL; a++){ printf("Stk %d", a); for (int k = 0; k <= 4; k++) printf(" %.10e", Stk[h][a][k]); printf("\n"); }
    for (int a = 0; a < NL; a++){ printf("S2 %d", a); for (int b = a; b < NL; b++) printf(" %.6e", S2[h][a][b]); printf("\n"); }
  }
  return 0;
}
