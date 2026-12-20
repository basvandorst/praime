/* Ronde 25, idee 7: recordgaten tussen opeenvolgende oneven semipriemen p<q (p, q oneven priem) tot X via gesegmenteerde zeef.
   Per segment van oneven getallen: cnt[i] = aantal kleine priemfactoren met multipliciteit (priemmachten p^k <= R), lg[i] = som ln p daarvan;
   een grote priemfactor (> sqrt R) is er precies als lg < ln n - 1. Ω(n) = cnt + [grote factor]. Semipriem p<q: Ω = 2 en geen kwadraat.
   gcc -O2 -o code/r25_07_grotegaten code/r25_07_grotegaten.c -lm ; ./code/r25_07_grotegaten 1000000000 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
int main(int argc, char **argv){
  uint64_t X = argc > 1 ? strtoull(argv[1], 0, 10) : 1000000000ULL;
  uint64_t SEG = argc > 2 ? strtoull(argv[2], 0, 10) : (1ULL << 22);   /* oneven getallen per segment */
  clock_t t0 = clock();
  uint64_t sq = (uint64_t)sqrt((double)X) + 2;
  uint8_t *small = calloc(sq + 1, 1); int np = 0;
  for (uint64_t i = 2; i <= sq; i++){ if (small[i]) continue; np++; for (uint64_t j = i * i; j <= sq; j += i) small[j] = 1; }
  uint32_t *P = malloc(sizeof(uint32_t) * np); float *LP = malloc(sizeof(float) * np); int k = 0;
  for (uint64_t i = 2; i <= sq; i++) if (!small[i]){ P[k] = (uint32_t)i; LP[k] = (float)log((double)i); k++; }
  uint8_t *cnt = malloc(SEG); float *lg = malloc(sizeof(float) * SEG);
  uint64_t prev = 0, maxgap = 0, nsemi = 0; int nrec = 0;
  uint64_t rec_g[200], rec_m[200];
  /* decade-checkpoints: max gap tot x */
  double chk[] = {1e5, 1e6, 1e7, 1e8, 1e9, 1e10}; int nchk = 0; while (nchk < 6 && chk[nchk] <= (double)X) nchk++;
  uint64_t chk_max[6]; uint64_t chk_cnt[6]; int ci = 0;
  for (uint64_t L = 3; L <= X; L += 2 * SEG){           /* segment: oneven n = L + 2i */
    uint64_t R = L + 2 * SEG - 2; if (R > X) R = X;
    uint64_t n_in = (R - L) / 2 + 1;
    memset(cnt, 0, n_in); memset(lg, 0, sizeof(float) * n_in);
    for (int j = 1; j < np; j++){                          /* j=0 is 2: oneven getallen hebben geen factor 2 */
      uint64_t p = P[j]; if (p * p > R) break;
      uint64_t pk = p;
      while (pk <= R){
        /* kleinste oneven veelvoud van pk >= L */
        uint64_t m = ((L + pk - 1) / pk) * pk; if ((m & 1) == 0) m += pk;
        uint64_t step = 2 * pk;
        for (uint64_t i = (m - L) / 2; i < n_in; i += step / 2){ cnt[i]++; lg[i] += LP[j]; }
        if (pk > R / p) break; pk *= p;
      }
    }
    for (uint64_t i = 0; i < n_in; i++){
      uint64_t n = L + 2 * i; if (n < 9) continue;
      int om = cnt[i]; double ln_n = log((double)n);
      if (lg[i] < ln_n - 1.0) om++;                      /* grote priemfactor */
      if (om != 2) continue;
      /* kwadraat uitsluiten: cnt==2 en lg ~ ln n en p^2: detecteer via isqrt */
      if (cnt[i] == 2){ uint64_t r = (uint64_t)sqrt((double)n); while (r * r > n) r--; while ((r + 1) * (r + 1) <= n) r++; if (r * r == n) continue; }
      nsemi++;
      while (ci < nchk && (double)n > chk[ci]){ chk_max[ci] = maxgap; chk_cnt[ci] = nsemi - 1; ci++; }
      if (prev){ uint64_t g = n - prev; if (g > maxgap){ maxgap = g; if (nrec < 200){ rec_g[nrec] = g; rec_m[nrec] = prev; nrec++; } } }
      prev = n;
    }
  }
  while (ci < nchk){ chk_max[ci] = maxgap; chk_cnt[ci] = nsemi; ci++; }
  printf("X = %llu, oneven semipriemen p<q: %llu, zeeftijd %.1f s\n", (unsigned long long)X, (unsigned long long)nsemi, (double)(clock() - t0) / CLOCKS_PER_SEC);
  printf("recordgaten (gat g = m' - m, bij m):\n");
  for (int i = 0; i < nrec; i++) printf("  g=%3llu  m=%llu\n", (unsigned long long)rec_g[i], (unsigned long long)rec_m[i]);
  printf("maximaal gat tot x:\n");
  for (int i = 0; i < nchk; i++){ double x = chk[i], l = log(x), ll = log(l); printf("  x=%.0e  S(x)=%llu  maxgap=%llu  ln^2x=%.1f  ln^2x/lnlnx=%.1f  gat/ln^2x=%.4f  gat*lnlnx/ln^2x=%.4f  gemiddeld gat=%.3f\n", x, (unsigned long long)chk_cnt[i], (unsigned long long)chk_max[i], l*l, l*l/ll, chk_max[i]/(l*l), chk_max[i]*ll/(l*l), x / (double)chk_cnt[i]); }
  return 0;
}
