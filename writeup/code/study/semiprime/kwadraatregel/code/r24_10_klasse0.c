/* Ronde 24, idee 10: aandeel oneven semipriemen p<q ≡ 0 (mod l) voor l = 3, 5, 7 als functie van x tot X (bit-zeef over oneven getallen, één sweep).
   S(x) = sum_{p <= sqrt x} [pi_odd(x/p) - pi_odd(p)]; klasse 0 mod l: pi_odd(x/l) - pi_odd(l).  gcc -O2 -o code/r24_10_klasse0 code/r24_10_klasse0.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
typedef struct { uint64_t t; int id; } TH;
static int cmp(const void *a, const void *b){ uint64_t x=((TH*)a)->t, y=((TH*)b)->t; return x<y?-1:x>y; }
int main(int argc, char **argv){
  uint64_t X = argc > 1 ? strtoull(argv[1], 0, 10) : 5000000000ULL;
  double chk[] = {1e5, 3e5, 1e6, 1e7, 1e8, 1e9, 5e9}; int nchk = 7; while (nchk > 0 && chk[nchk-1] > X) nchk--;
  clock_t t0 = clock();
  uint64_t n_odd = X/2 + 1; uint8_t *comp = calloc(n_odd/8 + 1, 1);
  #define ISC(i) (comp[(i)>>3] & (1u<<((i)&7)))
  #define SETC(i) (comp[(i)>>3] |= (1u<<((i)&7)))
  uint64_t sq = (uint64_t)sqrt((double)X) + 1;
  for (uint64_t n = 3; n <= sq; n += 2) if (!ISC(n>>1)) for (uint64_t m = n*n; m <= X; m += 2*n) SETC(m>>1);
  int np = 0; uint64_t *P = malloc(sizeof(uint64_t) * (sq + 10));
  for (uint64_t n = 3; n <= sq; n += 2) if (!ISC(n>>1)) P[np++] = n;
  /* drempels: per checkpoint j en priem p <= sqrt(x_j): x_j / p */
  int nT = 0; for (int j = 0; j < nchk; j++) for (int i = 0; i < np && (double)P[i]*P[i] <= chk[j]; i++) nT++;
  TH *T = malloc(sizeof(TH) * nT); uint64_t *val = malloc(sizeof(uint64_t) * nT); int k = 0;
  int *start = malloc(sizeof(int) * (nchk + 1));
  for (int j = 0; j < nchk; j++){ start[j] = k; uint64_t xj = (uint64_t)chk[j]; for (int i = 0; i < np && (double)P[i]*P[i] <= chk[j]; i++){ T[k].t = xj / P[i]; T[k].id = k; k++; } }
  start[nchk] = k;
  qsort(T, nT, sizeof(TH), cmp);
  /* pi_odd(p) voor p = P[i] is i+1 (index) */
  uint64_t cnt = 0; int ptr = 0;
  for (uint64_t n = 3; n <= X; n += 2){
    if (!ISC(n>>1)) cnt++;
    while (ptr < nT && T[ptr].t <= n + 1){ val[T[ptr].id] = cnt; ptr++; }
  }
  while (ptr < nT){ val[T[ptr].id] = cnt; ptr++; }
  printf("X = %llu, zeef+sweep %.1f s; kolommen: x, S(x) = #oneven semipriemen p<q, en per l = 3,5,7: aandeel klasse 0 = (pi(x/l) - pi(l))/S(x), 1/(l ln ln x), impliciet c in 1/(l (ln ln x + c))\n", (unsigned long long)X, (double)(clock()-t0)/CLOCKS_PER_SEC);
  for (int j = 0; j < nchk; j++){
    double S = 0; uint64_t xj = (uint64_t)chk[j]; double f[3] = {0,0,0}; int ls[3] = {3,5,7};
    for (int i = 0, kk = start[j]; i < np && (double)P[i]*P[i] <= chk[j]; i++, kk++){
      double c = (double)val[kk] - (double)(i + 1); if (c < 0) c = 0; S += c;
      for (int l = 0; l < 3; l++) if (P[i] == (uint64_t)ls[l]) f[l] = c;
    }
    double lll = log(log((double)xj));
    printf("x=%-12llu S=%-12.0f", (unsigned long long)xj, S);
    for (int l = 0; l < 3; l++){ double fr = f[l] / S; printf("  l=%d: %.5f  %.5f  c=%+.3f", ls[l], fr, 1.0/(ls[l]*lll), 1.0/(ls[l]*fr) - lll); }
    printf("\n");
  }
  return 0;
}
