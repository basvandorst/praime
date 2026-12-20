/* Ronde 28, idee 10: S(x) exact in logaritmische punten en het residu D(x) = Σ_{3<=p<=√x} [π(x/p) − R(x/p)] met R de Riemann-functie
   R(y) = Σ_n μ(n)/n li(y^{1/n}). Zeef oneven getallen tot X (bit), sweep met gesorteerde drempels x_j/p (zoals r24_10_klasse0.c).
   gcc -O2 -o code/r28_10_riemann code/r28_10_riemann.c -lm ; ./code/r28_10_riemann X NPTS XMIN > results/r28_10_raw.txt */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
typedef struct { uint64_t t; uint32_t id; } TH;
static int cmp(const void *a, const void *b){ uint64_t x=((TH*)a)->t, y=((TH*)b)->t; return x<y?-1:x>y; }
static double li(double x){ if (x < 2) return 0; double L = log(x), s = 0.5772156649015329 + log(L), term = 1.0; for (int k = 1; k < 400; k++){ term *= L / k; s += term / k; if (term / k < 1e-17 * fabs(s)) break; } return s; }
static const int MU[40] = {0,1,-1,-1,0,-1,1,-1,0,0,1,-1,0,-1,1,1,0,-1,0,-1,0,1,1,-1,0,0,1,0,0,-1,-1,-1,0,1,1,1,0,-1,1,1};
static double Rfun(double y){ double s = 0; for (int n = 1; n < 40; n++){ if (!MU[n]) continue; double yn = pow(y, 1.0 / n); if (yn < 1.2) break; s += MU[n] * li(yn) / n; } return s; }
int main(int argc, char **argv){
  uint64_t X = strtoull(argv[1], 0, 10); int NP = atoi(argv[2]); double XMIN = atof(argv[3]);
  clock_t t0 = clock();
  double *chk = malloc(sizeof(double) * NP); for (int j = 0; j < NP; j++) chk[j] = exp(log(XMIN) + (log((double)X) - log(XMIN)) * j / (NP - 1.0));
  uint64_t n_odd = X / 2 + 1; uint8_t *comp = calloc(n_odd / 8 + 1, 1);
  #define ISC(i) (comp[(i)>>3] & (1u<<((i)&7)))
  #define SETC(i) (comp[(i)>>3] |= (1u<<((i)&7)))
  uint64_t sq = (uint64_t)sqrt((double)X) + 1;
  for (uint64_t n = 3; n <= sq; n += 2) if (!ISC(n>>1)) for (uint64_t m = n*n; m <= X; m += 2*n) SETC(m>>1);
  int np = 0; uint64_t *P = malloc(sizeof(uint64_t) * (sq + 10));
  for (uint64_t n = 3; n <= sq; n += 2) if (!ISC(n>>1)) P[np++] = n;
  uint64_t nT = 0; for (int j = 0; j < NP; j++) for (int i = 0; i < np && (double)P[i]*P[i] <= chk[j]; i++) nT++;
  TH *T = malloc(sizeof(TH) * nT); uint32_t *val = malloc(sizeof(uint32_t) * nT); uint64_t k = 0;
  uint64_t *start = malloc(sizeof(uint64_t) * (NP + 1));
  for (int j = 0; j < NP; j++){ start[j] = k; uint64_t xj = (uint64_t)chk[j]; for (int i = 0; i < np && (double)P[i]*P[i] <= chk[j]; i++){ T[k].t = xj / P[i]; T[k].id = (uint32_t)k; k++; } }
  start[NP] = k;
  qsort(T, nT, sizeof(TH), cmp);
  fprintf(stderr, "zeef klaar %.1f s, %llu drempels\n", (double)(clock()-t0)/CLOCKS_PER_SEC, (unsigned long long)nT);
  uint64_t cnt = 0, ptr = 0;   /* cnt = aantal oneven priemen <= n */
  for (uint64_t n = 3; n <= X; n += 2){
    if (!ISC(n>>1)) cnt++;
    while (ptr < nT && T[ptr].t <= n + 1){ val[T[ptr].id] = (uint32_t)cnt; ptr++; }
  }
  while (ptr < nT){ val[T[ptr].id] = (uint32_t)cnt; ptr++; }
  fprintf(stderr, "sweep klaar %.1f s\n", (double)(clock()-t0)/CLOCKS_PER_SEC);
  printf("# x  S_exact  D=Σ[π(x/p)−R(x/p)]  Sli=Σ[li(x/p)−1−π_odd(p)]  SR=Σ[R(x/p)−1−π_odd(p)]  npr\n");
  for (int j = 0; j < NP; j++){
    double S = 0, D = 0, Sli = 0, SR = 0; uint64_t xj = (uint64_t)chk[j]; int npr = 0;
    for (int i = 0, kk = (int)start[j]; i < np && (double)P[i]*P[i] <= chk[j]; i++, kk++){
      double c = (double)val[kk] - (double)(i + 1); if (c < 0) c = 0; S += c; npr++;
      double y = (double)xj / (double)P[i]; double Ry = Rfun(y), ly = li(y);
      D += ((double)val[kk] + 1.0) - Ry;           /* π(y) = π_odd(y) + 1 */
      Sli += ly - 1.0 - (double)(i + 1); SR += Ry - 1.0 - (double)(i + 1);
    }
    printf("%.6f %.0f %.4f %.4f %.4f %d\n", chk[j], S, D, Sli, SR, npr);
  }
  fprintf(stderr, "klaar %.1f s\n", (double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
