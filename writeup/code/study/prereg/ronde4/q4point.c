#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;

static const double TAIL3 = 0.62396974908642157354258097565482;

static u64 *irrlist[33];
static u64 nirr[33];
static int factor_maxd = 0;

static int degree(u64 a){ return a ? 63 - __builtin_clzll(a) : -1; }

static u64 polyrem(u64 f, u64 g){
  int dg = degree(g);
  while(degree(f) >= dg) f ^= g << (degree(f) - dg);
  return f;
}

static u64 polydiv(u64 f, u64 g){
  int dg = degree(g);
  u64 q = 0;
  while(degree(f) >= dg){ int s = degree(f) - dg; q |= 1ull << s; f ^= g << s; }
  return q;
}

static void build_small(int maxd){
  factor_maxd = maxd;
  for(int d = 1; d <= maxd; d++){
    u64 cap = 1ull << d, nw = (d >= 6) ? (cap >> 6) : 1, mask = cap - 1;
    u64 *bs = malloc(nw * 8);
    for(u64 i = 0; i < nw; i++) bs[i] = ~0ull;
    for(int e = 1; e <= d / 2; e++) for(u64 i = 0; i < nirr[e]; i++){
      u64 gb = irrlist[e][i];
      int k = d - e;
      u64 idx = (gb << k) & mask, cnt = 1ull << k;
      for(u64 s = 0; s < cnt; s++){
        bs[idx >> 6] &= ~(1ull << (idx & 63));
        if(s + 1 < cnt){ int j = __builtin_ctzll(s + 1); idx ^= (gb << j) & mask; }
      }
    }
    u64 c = 0;
    for(u64 i = 0; i < nw; i++) c += __builtin_popcountll(bs[i]);
    irrlist[d] = malloc((c ? c : 1) * 8);
    nirr[d] = 0;
    for(u64 low = 0; low < cap; low++)
      if((bs[low >> 6] >> (low & 63)) & 1) irrlist[d][nirr[d]++] = (1ull << d) | low;
    free(bs);
  }
}

static u64 *B;
static u64 nwords;
static u64 Icount;

static void sieve(int n){
  nwords = (n >= 6) ? (1ull << (n - 6)) : 1;
  B = malloc(nwords * 8);
  memset(B, 0xff, nwords * 8);
  u64 mask = (1ull << n) - 1;
  for(int d = 1; d <= n / 2; d++){
    int k = n - d;
    for(u64 a = 0; a < nirr[d]; a++){
      u64 gb = irrlist[d][a];
      u64 idx = (gb << k) & mask, cnt = 1ull << k;
      for(u64 s = 0; s < cnt; s++){
        B[idx >> 6] &= ~(1ull << (idx & 63));
        if(s + 1 < cnt){ int i = __builtin_ctzll(s + 1); idx ^= (gb << i) & mask; }
      }
    }
  }
  Icount = 0;
  for(u64 w = 0; w < nwords; w++) Icount += __builtin_popcountll(B[w]);
}

static const u64 SW[6] = {0x5555555555555555ull, 0x3333333333333333ull, 0x0F0F0F0F0F0F0F0Full,
                          0x00FF00FF00FF00FFull, 0x0000FFFF0000FFFFull, 0x00000000FFFFFFFFull};

static inline u64 xorperm(u64 x, int lo){
  while(lo){ int j = __builtin_ctz(lo); int s = 1 << j; u64 m = SW[j];
    x = ((x & m) << s) | ((x >> s) & m); lo &= lo - 1; }
  return x;
}

static u64 twins(u64 h){
  u64 hi = h >> 6; int lo = (int)(h & 63);
  u64 c = 0;
  for(u64 w = 0; w < nwords; w++) c += __builtin_popcountll(B[w] & xorperm(B[w ^ hi], lo));
  return c;
}

static u64 n4(u64 h, u64 k){
  u64 m = h ^ k;
  u64 hi = h >> 6, ki = k >> 6, mi = m >> 6;
  int lh = (int)(h & 63), lk = (int)(k & 63), lm = (int)(m & 63);
  u64 c = 0;
  for(u64 w = 0; w < nwords; w++){
    u64 v = B[w] & xorperm(B[w ^ hi], lh) & xorperm(B[w ^ ki], lk) & xorperm(B[w ^ mi], lm);
    c += __builtin_popcountll(v);
  }
  return c;
}

static int factor_ge3(u64 f, u64 *out){
  int m = 0;
  for(int d = 1; d <= factor_maxd && degree(f) >= d; d++)
    for(u64 i = 0; i < nirr[d]; i++){
      u64 P = irrlist[d][i];
      if(polyrem(f, P)) continue;
      if(d >= 3) out[m++] = P;
      while(polyrem(f, P) == 0) f = polydiv(f, P);
    }
  if(degree(f) >= 1) out[m++] = f;
  return m;
}

static double s4(u64 h, u64 k){
  u64 m = h ^ k;
  if(h == 0 || k == 0 || h == k) return 0.0;
  if((h & 1) || (k & 1)) return 0.0;
  if(__builtin_parityll(h) || __builtin_parityll(k)) return 0.0;
  int c2 = (polyrem(h, 7) == 0) + (polyrem(k, 7) == 0) + (polyrem(m, 7) == 0);
  if(c2 == 0) return 0.0;
  double s = 64.0;
  s *= (c2 == 3) ? 1.0 / (0.75 * 0.75 * 0.75) : 0.5 / (0.75 * 0.75 * 0.75 * 0.75);
  u64 pf[256];
  int np = factor_ge3(h, pf);
  np += factor_ge3(k, pf + np);
  np += factor_ge3(m, pf + np);
  for(int i = 0; i < np; i++){
    int dup = 0;
    for(int j = 0; j < i; j++) if(pf[j] == pf[i]) dup = 1;
    if(dup) continue;
    double ip = 1.0 / (double)(1ull << degree(pf[i]));
    int all = (polyrem(h, pf[i]) == 0) && (polyrem(k, pf[i]) == 0);
    s *= all ? (1.0 - ip) / (1.0 - 4.0 * ip) : (1.0 - 2.0 * ip) / (1.0 - 4.0 * ip);
  }
  return s * TAIL3;
}

static int nu_at(u64 h, u64 k, u64 P){
  u64 r[4], m = h ^ k;
  r[0] = polyrem(0, P); r[1] = polyrem(h, P); r[2] = polyrem(k, P); r[3] = polyrem(m, P);
  int c = 0;
  for(int i = 0; i < 4; i++){
    int dup = 0;
    for(int j = 0; j < i; j++) if(r[j] == r[i]) dup = 1;
    if(!dup) c++;
  }
  return c;
}

static int irr_trial(u64 f){
  int df = degree(f);
  for(int d = 1; d <= df / 2; d++)
    for(u64 i = 0; i < nirr[d]; i++) if(polyrem(f, irrlist[d][i]) == 0) return 0;
  return 1;
}

static u64 brute(int n, u64 h, u64 k){
  u64 c = 0, top = 1ull << n;
  for(u64 low = 0; low < top; low++){
    u64 f = top | low;
    if(!irr_trial(f)) continue;
    if(!irr_trial(top | (low ^ h))) continue;
    if(!irr_trial(top | (low ^ k))) continue;
    if(!irr_trial(top | (low ^ h ^ k))) continue;
    c++;
  }
  return c;
}

int main(int argc, char **argv){
  if(argc < 3){ fprintf(stderr, "usage: q4point mode n [args]\n"); return 1; }
  const char *mode = argv[1];
  int n = atoi(argv[2]);
  int fd = n / 2 > 12 ? n / 2 : 12;
  build_small(fd);

  if(!strcmp(mode, "nu")){
    u64 h = strtoull(argv[3], 0, 10), k = strtoull(argv[4], 0, 10);
    for(int d = 1; d <= 6; d++) for(u64 i = 0; i < nirr[d]; i++){
      u64 P = irrlist[d][i];
      int nu = nu_at(h, k, P);
      int dh = (polyrem(h, P) == 0), dk = (polyrem(k, P) == 0), dm = (polyrem(h ^ k, P) == 0);
      printf("P %llu deg %d  nu %d  divides h:%d k:%d h+k:%d  count %d\n",
             (unsigned long long)P, d, nu, dh, dk, dm, dh + dk + dm);
    }
    return 0;
  }

  if(!strcmp(mode, "brute")){
    sieve(n);
    printf("n %d I %llu\n", n, (unsigned long long)Icount);
    for(int a = 3; a + 1 < argc; a += 2){
      u64 h = strtoull(argv[a], 0, 10), k = strtoull(argv[a + 1], 0, 10);
      printf("h %llu k %llu brute %llu bitset %llu\n", (unsigned long long)h,
             (unsigned long long)k, (unsigned long long)brute(n, h, k),
             (unsigned long long)n4(h, k));
    }
    return 0;
  }

  if(!strcmp(mode, "ksum")){
    sieve(n);
    u64 h = strtoull(argv[3], 0, 10);
    u64 t = twins(h), s = 0;
    for(u64 k = 0; k < (1ull << n); k++) s += n4(h, k);
    printf("n %d h %llu twins %llu twins^2 %llu sum_k N4 %llu diff %lld\n", n,
           (unsigned long long)h, (unsigned long long)t, (unsigned long long)(t * t),
           (unsigned long long)s, (long long)(s - t * t));
    printf("  N4(h,0) %llu  N4(h,h) %llu  sum over k!=0,h %llu  twins^2-2*twins %llu\n",
           (unsigned long long)n4(h, 0), (unsigned long long)n4(h, h),
           (unsigned long long)(s - n4(h, 0) - n4(h, h)),
           (unsigned long long)(t * t - 2 * t));
    return 0;
  }

  if(!strcmp(mode, "pairs")){
    sieve(n);
    fprintf(stderr, "n %d I %llu nwords %llu\n", n, (unsigned long long)Icount,
            (unsigned long long)nwords);
    double i4 = (double)Icount * (double)Icount * (double)Icount * (double)Icount;
    double scale = i4 / ldexp(1.0, 3 * n);
    double rootn = ldexp(1.0, n / 2) * ((n & 1) ? 1.4142135623730951 : 1.0);
    char line[256];
    printf("n h k degh degk degsum N4 S4 pred Z4 c2 cfdeg\n");
    while(fgets(line, sizeof line, stdin)){
      u64 h, k;
      if(sscanf(line, "%llu %llu", (unsigned long long *)&h, (unsigned long long *)&k) != 2) continue;
      double S = s4(h, k);
      if(S == 0.0){ fprintf(stderr, "skip inadmissible %llu %llu\n",
                            (unsigned long long)h, (unsigned long long)k); continue; }
      u64 c = n4(h, k);
      double pred = S * scale;
      double z = (double)n * (double)n * ((double)c - pred) / rootn;
      int c2 = (polyrem(h, 7) == 0) + (polyrem(k, 7) == 0) + (polyrem(h ^ k, 7) == 0);
      u64 g = h, b = k;
      while(b){ u64 r = polyrem(g, b); g = b; b = r; }
      printf("%d %llu %llu %d %d %d %llu %.10f %.6f %.6f %d %d\n", n,
             (unsigned long long)h, (unsigned long long)k, degree(h), degree(k),
             degree(h ^ k), (unsigned long long)c, S, pred, z, c2, degree(g));
      fflush(stdout);
    }
    return 0;
  }

  fprintf(stderr, "unknown mode %s\n", mode);
  return 1;
}
