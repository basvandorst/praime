/* Ronde 28, idee 6: laagtellingen rechtstreeks uit priemen (geen semipriemzeef): voor lagen p in LAG telt venster w het aantal priemen q met
   p*q in [LO + w*H, LO + (w+1)*H). Dat is exact de laag-p-telling van oneven semipriemen (op q > p en kwadraten na, verwaarloosbaar bij LO >= 1e8).
   Uitvoer: binair bestand met uint16 tellingen, lay-out [w][laag].  gcc -O2 -o code/r28_06_kruiscov code/r28_06_kruiscov.c -lm
   ./code/r28_06_kruiscov LO HI H uitvoer.bin */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#define NLAG 24
static const int LAG[NLAG] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
int main(int argc, char **argv){
  uint64_t LO = strtoull(argv[1],0,10), HI = strtoull(argv[2],0,10), H = strtoull(argv[3],0,10); const char *fn = argv[4];
  clock_t t0 = clock();
  uint64_t NW = (HI - LO) / H; uint64_t QMAX = HI / 3 + 1;
  /* oneven-zeef tot QMAX (bit per oneven getal) */
  uint64_t nb = QMAX / 2 + 1; uint8_t *comp = calloc(nb / 8 + 1, 1);
  #define ISC(i) (comp[(i)>>3] & (1u<<((i)&7)))
  #define SETC(i) (comp[(i)>>3] |= (1u<<((i)&7)))
  uint64_t sq = (uint64_t)sqrt((double)QMAX) + 1;
  for (uint64_t n = 3; n <= sq; n += 2) if (!ISC(n>>1)) for (uint64_t m = n*n; m <= QMAX; m += 2*n) SETC(m>>1);
  uint16_t *cnt = calloc(NW * NLAG, sizeof(uint16_t));
  uint64_t nq = 0;
  for (uint64_t q = 3; q <= QMAX; q += 2){
    if (ISC(q>>1)) continue; nq++;
    for (int l = 0; l < NLAG; l++){
      uint64_t p = LAG[l]; if (q <= p) continue;
      uint64_t n = p * q; if (n < LO) continue; if (n >= HI) break;
      cnt[((n - LO) / H) * NLAG + l]++;
    }
  }
  FILE *f = fopen(fn, "wb"); fwrite(cnt, sizeof(uint16_t), NW * NLAG, f); fclose(f);
  uint64_t tot[NLAG] = {0}; for (uint64_t w = 0; w < NW; w++) for (int l = 0; l < NLAG; l++) tot[l] += cnt[w*NLAG+l];
  printf("LO %llu HI %llu H %llu NW %llu priemen_tot_QMAX %llu tijd %.1f\n", (unsigned long long)LO, (unsigned long long)HI, (unsigned long long)H, (unsigned long long)NW, (unsigned long long)nq, (double)(clock()-t0)/CLOCKS_PER_SEC);
  for (int l = 0; l < NLAG; l++) printf("laag %d totaal %llu\n", LAG[l], (unsigned long long)tot[l]);
  return 0;
}
