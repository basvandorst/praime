/* Ronde 28, idee 6: zeeffluctuatie — per venster van H het aantal gehele n in [LO+wH, LO+(w+1)H) zonder priemfactor in 5..97 (en apart: zonder 3..97).
   gcc -O2 -o code/r28_06_ruw code/r28_06_ruw.c ; ./code/r28_06_ruw LO HI H uit.bin   (uint16 per venster: [ruw5_97, ruw3_97]) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int main(int argc, char **argv){
  uint64_t LO = strtoull(argv[1],0,10), HI = strtoull(argv[2],0,10), H = strtoull(argv[3],0,10); uint64_t N = HI - LO, NW = N / H;
  static const int PR[] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
  uint8_t *m5 = calloc(N / 8 + 1, 1), *m3 = calloc(N / 8 + 1, 1);
  for (int i = 0; i < 24; i++){ uint64_t p = PR[i]; uint64_t s = (LO + p - 1) / p * p - LO; for (uint64_t k = s; k < N; k += p){ m3[k>>3] |= 1u << (k&7); if (p != 3) m5[k>>3] |= 1u << (k&7); } }
  uint16_t *out = calloc(NW * 2, sizeof(uint16_t));
  for (uint64_t k = 0; k < NW * H; k++){ if ((LO + k) % 2 == 0) continue; uint64_t w = k / H; if (!(m5[k>>3] & (1u << (k&7)))) out[2*w]++; if (!(m3[k>>3] & (1u << (k&7)))) out[2*w+1]++; }
  FILE *f = fopen(argv[4], "wb"); fwrite(out, sizeof(uint16_t), NW * 2, f); fclose(f);
  uint64_t t5 = 0, t3 = 0; for (uint64_t w = 0; w < NW; w++){ t5 += out[2*w]; t3 += out[2*w+1]; }
  printf("NW %llu ruw(5..97) totaal %llu, ruw(3..97) totaal %llu\n", (unsigned long long)NW, (unsigned long long)t5, (unsigned long long)t3);
  return 0;
}
