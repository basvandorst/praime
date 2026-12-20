/* Ronde 27, idee 8: gatstatistiek van oneven semipriemen p<q op [LO, X) per restklasse mod 30 van het linker eindpunt:
   hist[r][g/2], N[r], paartellingen pairs[r][k] = #{m ≡ r (mod 30): m, m+2k beide semipriem} (k ≤ KMAX),
   en gat-gat-sommen per klasse van het middelste punt (lag-1-correlatie van opeenvolgende gaten).
   gcc -O2 -o code/r27_08_markovhazard code/r27_08_markovhazard.c -lm ; ./code/r27_08_markovhazard LO X */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#define GMAX 100
#define KMAX 60
static uint64_t hist[30][GMAX + 2], Ncl[30], pairs[30][KMAX + 1];
static double Sg[30], Sgg[30], Sg1[30], Sg2[30], Sgsq1[30], Sgsq2[30]; static uint64_t Ng[30];
static uint64_t T[30][30];
int main(int argc, char **argv){
  uint64_t LO = strtoull(argv[1], 0, 10), X = strtoull(argv[2], 0, 10);
  uint64_t SEG = 1ULL << 22; clock_t t0 = clock();
  uint64_t sq = (uint64_t)sqrt((double)X) + 2;
  uint8_t *small = calloc(sq + 1, 1); int np = 0;
  for (uint64_t i = 2; i <= sq; i++){ if (small[i]) continue; np++; for (uint64_t j = i * i; j <= sq; j += i) small[j] = 1; }
  uint32_t *P = malloc(sizeof(uint32_t) * np); float *LP = malloc(sizeof(float) * np); int k = 0;
  for (uint64_t i = 2; i <= sq; i++) if (!small[i]){ P[k] = (uint32_t)i; LP[k] = (float)log((double)i); k++; }
  uint8_t *cnt = malloc(SEG); float *lg = malloc(sizeof(float) * SEG);
  uint64_t nw = SEG / 64 + 4; uint64_t *W = calloc(nw, sizeof(uint64_t));
  /* maskers: T[s][r] = bits b met (s + 2b) mod 30 == r, s = restklasse van het woordbegin */
  for (int s = 0; s < 30; s++) for (int b = 0; b < 64; b++){ int r = (s + 2 * b) % 30; T[s][r] |= 1ULL << b; }
  uint64_t prev = 0, gprev = 0; int prevr = -1;
  for (uint64_t L = LO | 1; L < X; L += 2 * SEG){
    uint64_t R = L + 2 * SEG - 2; if (R >= X) R = X - 1; if (!(R & 1)) R--;
    uint64_t n_in = (R - L) / 2 + 1;
    memset(cnt, 0, n_in); memset(lg, 0, sizeof(float) * n_in); memset(W, 0, nw * sizeof(uint64_t));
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
      int rc = (int)(n % 30); Ncl[rc]++;
      if (prev){
        uint64_t g = n - prev; int b = (int)(g / 2); if (b > GMAX) b = GMAX + 1; hist[prevr][b]++;
        if (gprev){ /* middelste punt = prev met klasse prevr: (gprev, g) */
          Ng[prevr]++; Sg1[prevr] += gprev; Sg2[prevr] += g; Sgg[prevr] += (double)gprev * g; Sgsq1[prevr] += (double)gprev * gprev; Sgsq2[prevr] += (double)g * g;
        }
        gprev = g;
      }
      prev = n; prevr = rc;
    }
    uint64_t nwords = (n_in + 63) / 64;
    for (uint64_t w = 0; w < nwords; w++){
      int s = (int)((L + 128 * w) % 30);
      uint64_t Ww = W[w]; if (!Ww) continue;
      for (int kk = 1; kk <= KMAX; kk++){
        int ws = kk >> 6, bs = kk & 63; if (w + ws + 1 >= nwords + 1) break;
        uint64_t hi = (w + ws + 1 < nwords) ? W[w + ws + 1] : 0; uint64_t lo = (w + ws < nwords) ? W[w + ws] : 0;
        uint64_t sh = bs ? ((lo >> bs) | (hi << (64 - bs))) : lo;
        uint64_t both = Ww & sh; if (!both) continue;
        for (int r = 1; r < 30; r += 2) if (T[s][r]) pairs[r][kk] += __builtin_popcountll(both & T[s][r]);
      }
    }
  }
  printf("LO %llu X %llu tijd %.1f\n", (unsigned long long)LO, (unsigned long long)X, (double)(clock() - t0) / CLOCKS_PER_SEC);
  for (int r = 1; r < 30; r += 2){
    printf("N %d %llu\n", r, (unsigned long long)Ncl[r]);
    printf("HIST %d", r); for (int b = 1; b <= GMAX + 1; b++) printf(" %llu", (unsigned long long)hist[r][b]); printf("\n");
    printf("PAIRS %d", r); for (int kk = 1; kk <= KMAX; kk++) printf(" %llu", (unsigned long long)pairs[r][kk]); printf("\n");
    printf("GG %d %llu %.6e %.6e %.6e %.6e %.6e\n", r, (unsigned long long)Ng[r], Sg1[r], Sg2[r], Sgg[r], Sgsq1[r], Sgsq2[r]);
  }
  return 0;
}
