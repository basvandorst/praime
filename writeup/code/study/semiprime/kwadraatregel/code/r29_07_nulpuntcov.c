/* Ronde 29, idee 7: oscillatie van de laagtellingen uit de expliciete formule, zonder ruis.
   Voor elke venstergrens x_w = LO + w*H (w = 0..NW) en elke laag p: O_p(x) = -2 Σ_{γ} Re[ y^ρ / (ρ ln y) ],  y = x/p, ρ = 1/2 + iγ
   (eerste term van li(y^ρ); dit is het oscillerende deel van π(y) − R(y)). Lagen: 24 kleine p (3..97) apart; rest p > 97, p ≤ √x in drie delen
   (97,10³], (10³,10⁴], (10⁴,√x] — zelfde lay-out als r28_06_kruiscov27.c (27 kolommen), maar doubles en NW+1 grenzen.
   gcc -O2 -o code/r29_07_nulpuntcov code/r29_07_nulpuntcov.c -lm ; ./code/r29_07_nulpuntcov LO HI H NZ uit.bin */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <complex.h>
#include <time.h>
#define NLAG 27
static const int LAG[24] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
static const double Z[30] = {14.134725142, 21.022039639, 25.010857580, 30.424876126, 32.935061588, 37.586178159, 40.918719012, 43.327073281, 48.005150881, 49.773832478,
  52.970321478, 56.446247697, 59.347044003, 60.831778525, 65.112544048, 67.079810529, 69.546401711, 72.067157674, 75.704690699, 77.144840069,
  79.337375020, 82.910380854, 84.735492981, 87.425274613, 88.809111208, 92.491899271, 94.651344041, 95.870634228, 98.831194218, 101.317851006};
static double osc(double y, int NZ){
  double ly = log(y), sq = sqrt(y), s = 0;
  for (int k = 0; k < NZ; k++){
    double g = Z[k]; double complex rho = 0.5 + I*g;
    double complex t = sq * cexp(I * g * ly) / (rho * ly);
    s += -2.0 * creal(t);
  }
  return s;
}
int main(int argc, char **argv){
  double LO = atof(argv[1]), HI = atof(argv[2]), H = atof(argv[3]); int NZ = atoi(argv[4]); const char *fn = argv[5];
  clock_t t0 = clock();
  uint64_t NW = (uint64_t)((HI - LO) / H + 0.5);
  uint64_t PM = (uint64_t)sqrt(HI) + 2; uint8_t *c = calloc(PM + 1, 1); int np = 0;
  for (uint64_t i = 2; i <= PM; i++){ if (c[i]) continue; np++; for (uint64_t j = i*i; j <= PM; j += i) c[j] = 1; }
  uint32_t *P = malloc(sizeof(uint32_t) * np); int k = 0; for (uint64_t i = 2; i <= PM; i++) if (!c[i]) P[k++] = (uint32_t)i;
  double *out = calloc((NW + 1) * NLAG, sizeof(double));
  for (uint64_t w = 0; w <= NW; w++){
    double x = LO + w * H;
    for (int l = 0; l < 24; l++) out[w*NLAG + l] = osc(x / LAG[l], NZ);
    for (int i = 0; i < np; i++){
      double p = P[i]; if (p <= 97) continue; if (p * p > x) break;
      int col = p <= 1000 ? 24 : (p <= 10000 ? 25 : 26);
      out[w*NLAG + col] += osc(x / p, NZ);
    }
  }
  FILE *f = fopen(fn, "wb"); fwrite(out, sizeof(double), (NW + 1) * NLAG, f); fclose(f);
  printf("LO %.0f HI %.0f H %.0f NW %llu NZ %d priemen<=sqrt(HI) %d tijd %.1f s\n", LO, HI, H, (unsigned long long)NW, NZ, np, (double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
