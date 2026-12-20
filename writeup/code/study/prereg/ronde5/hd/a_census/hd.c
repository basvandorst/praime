#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <quadmath.h>
typedef unsigned long long u64;
typedef long double complex lc;
typedef __complex128 qc;

static const long double TWO_PI = 6.28318530717958647692528676655900577L;
static int E;
static u64 N, PP, TOP;
static u64 prm[5000];
static int np;
static u64 small[200];
static int nsmall;
static u64 nfac[16];
static int nnf;
static u64 divs[64];
static int ndiv;
static unsigned *logt;
static unsigned char *kof;
static FILE *fgrp, *fhit;

static int deg(u64 a) { return 63 - __builtin_clzll(a); }
static u64 pmod(u64 a, u64 p) { int dp = deg(p); while (a && deg(a) >= dp) a ^= p << (deg(a) - dp); return a; }
static u64 mulmod(u64 a, u64 b) { u64 r = 0; while (b) { if (b & 1) r ^= a; b >>= 1; a <<= 1; if (a & TOP) a ^= PP; } return r; }
static u64 powmod(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mulmod(r, a); a = mulmod(a, a); e >>= 1; } return r; }
static u64 gcdu(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }

static int irreducible_by_small(u64 f) {
  int e = deg(f);
  for (int i = 0; i < nsmall && 2 * deg(small[i]) <= e; i++) if (pmod(f, small[i]) == 0) return 0;
  return 1;
}

static void build_primes(void) {
  nsmall = 0;
  for (int e = 1; 2 * e <= E; e++)
    for (u64 f = 1ull << e; f < (2ull << e); f++)
      if (irreducible_by_small(f)) small[nsmall++] = f;
  np = 0;
  for (u64 f = (1ull << E) | 1; f < (2ull << E); f += 2)
    if (irreducible_by_small(f)) prm[np++] = f;
}

static void factor_n(void) {
  u64 m = N; nnf = 0;
  for (u64 q = 2; q * q <= m; q++) if (m % q == 0) { nfac[nnf++] = q; while (m % q == 0) m /= q; }
  if (m > 1) nfac[nnf++] = m;
  ndiv = 0;
  for (u64 d = 1; d <= N; d++) if (N % d == 0) divs[ndiv++] = d;
}

static int div_index(u64 m) { for (int i = 0; i < ndiv; i++) if (divs[i] == m) return i; return -1; }

static int lift_k(u64 m) {
  if (m == 1) return 0;
  for (int k = 1; k < E; k++) if (E % k == 0 && ((1ull << k) - 1) % m == 0) return k;
  return 0;
}

static int minus1(u64 m) {
  if (m <= 2) return 0;
  u64 x = 1;
  for (int a = 1; a <= 2 * E; a++) { x = x * 2 % m; if (x == m - 1) return 1; }
  return 0;
}

static int jclass(u64 j) {
  u64 m = N / gcdu(j, N);
  if (lift_k(m)) return 1;
  if (minus1(m)) return 2;
  return 0;
}

static u64 find_gen(void) {
  for (u64 g = 2;; g++) {
    int ok = 1;
    for (int i = 0; i < nnf; i++) if (powmod(g, N / nfac[i]) == 1) { ok = 0; break; }
    if (ok) return g;
  }
}

static void ratcheck(long double x, int *den, long long *num, long double *err) {
  long double y = x; long long p0 = 0, q0 = 1, p1 = 1, q1 = 0;
  *den = 0; *num = 0; *err = 1;
  for (int it = 0; it < 40; it++) {
    long long a = (long long)floorl(y);
    long long p2 = a * p1 + p0, q2 = a * q1 + q0;
    if (q2 > 1000) break;
    *err = fabsl(x - (long double)p2 / q2); *den = (int)q2; *num = p2;
    p0 = p1; q0 = q1; p1 = p2; q1 = q2;
    long double fr = y - a; if (fr < 1e-15L) break; y = 1 / fr;
  }
}

static u64 curL;
static int *cntt;
static long double *cosL, *sinL;
static __float128 *cosQ, *sinQ;
static u64 qL;
static u64 tabL;

static void build_tables(u64 L) {
  curL = L;
  if (L < N) {
    free(cntt); cntt = calloc((size_t)E * L, sizeof(int));
    for (u64 f = 1; f <= N; f++) cntt[deg(f) * L + logt[f] % L]++;
  }
  if (tabL != L) {
    free(cosL); free(sinL);
    cosL = malloc(L * sizeof(long double)); sinL = malloc(L * sizeof(long double));
    for (u64 s = 0; s < L; s++) { cosL[s] = cosl(TWO_PI * (long double)s / L); sinL[s] = sinl(TWO_PI * (long double)s / L); }
    tabL = L;
  }
}

static void ensure_quad(u64 L) {
  if (qL == L) return;
  free(cosQ); free(sinQ);
  cosQ = malloc(L * sizeof(__float128)); sinQ = malloc(L * sizeof(__float128));
  __float128 tp = 2 * M_PIq;
  for (u64 s = 0; s < L; s++) { cosQ[s] = cosq(tp * s / L); sinQ[s] = sinq(tp * s / L); }
  qL = L;
}

static void coeffs_ld(u64 jj, long double *cr, long double *ci) {
  u64 L = curL;
  for (int k = 0; k < E; k++) cr[k] = ci[k] = 0;
  if (L == N) {
    u64 idx = 0;
    for (u64 r = 0; r < N; r++) { int k = kof[r]; cr[k] += cosL[idx]; ci[k] += sinL[idx]; idx += jj; if (idx >= L) idx -= L; }
    return;
  }
  for (int k = 0; k < E; k++) {
    int *row = cntt + (size_t)k * L; u64 idx = 0;
    for (u64 r = 0; r < L; r++) { if (row[r]) { cr[k] += row[r] * cosL[idx]; ci[k] += row[r] * sinL[idx]; } idx += jj; if (idx >= L) idx -= L; }
  }
}

static void coeffs_q(u64 jj, __float128 *cr, __float128 *ci) {
  u64 L = curL;
  ensure_quad(L);
  for (int k = 0; k < E; k++) cr[k] = ci[k] = 0;
  if (L == N) {
    u64 idx = 0;
    for (u64 r = 0; r < N; r++) { int k = kof[r]; cr[k] += cosQ[idx]; ci[k] += sinQ[idx]; idx += jj; if (idx >= L) idx -= L; }
    return;
  }
  for (int k = 0; k < E; k++) {
    int *row = cntt + (size_t)k * L; u64 idx = 0;
    for (u64 r = 0; r < L; r++) { if (row[r]) { cr[k] += row[r] * cosQ[idx]; ci[k] += row[r] * sinQ[idx]; } idx += jj; if (idx >= L) idx -= L; }
  }
}

static long dbl_refined, weil_fail, l1_fail, dk_slow;
static long double max_l1, max_weil;

static int roots_ld(long double *cr, long double *ci, lc *a, lc *z) {
  lc c[20], q[20];
  for (int k = 0; k < E; k++) c[k] = cr[k] + I * ci[k];
  lc s = 0; long double scale = 0;
  for (int k = 0; k < E; k++) { s += c[k]; q[k] = s; scale += cabsl(c[k]); }
  long double l1 = cabsl(q[E - 1]) / scale;
  if (l1 > max_l1) max_l1 = l1;
  if (l1 > 1e-12L) l1_fail++;
  int n = E - 2;
  long double f = 1;
  for (int k = 0; k <= n; k++) { a[k] = q[k] * f; f /= sqrtl(2.0L); }
  lc lead = a[n];
  for (int k = 0; k <= n; k++) a[k] /= lead;
  for (int k = 0; k < n; k++) z[k] = 0.9L * cexpl(I * (0.4L + TWO_PI * k / n));
  int it;
  for (it = 0; it < 2000; it++) {
    long double mv = 0;
    for (int k = 0; k < n; k++) {
      lc pv = 1; for (int i = n - 1; i >= 0; i--) pv = pv * z[k] + a[i];
      lc den = 1; for (int j = 0; j < n; j++) if (j != k) den *= (z[k] - z[j]);
      lc dz = pv / den; z[k] -= dz; long double ad = cabsl(dz); if (ad > mv) mv = ad;
    }
    if (mv < 1e-16L) break;
  }
  if (it > 300) dk_slow++;
  for (int k = 0; k < n; k++) {
    for (int t = 0; t < 4; t++) {
      lc pv = 1, dv = 0; for (int i = n - 1; i >= 0; i--) { dv = dv * z[k] + pv; pv = pv * z[k] + a[i]; }
      if (cabsl(dv) < 1e-30L) break;
      z[k] -= pv / dv;
    }
    long double w = fabsl(cabsl(z[k]) - 1);
    if (w > max_weil) max_weil = w;
    if (w > 1e-9L) weil_fail++;
  }
  return n;
}

static void roots_q(u64 jj, lc *zl, int n, __float128 *th) {
  __float128 cr[20], ci[20];
  coeffs_q(jj, cr, ci);
  qc c[20], q[20], a[20], zq[20];
  for (int k = 0; k < E; k++) { __real__ c[k] = cr[k]; __imag__ c[k] = ci[k]; }
  qc s = 0;
  for (int k = 0; k < E; k++) { s += c[k]; q[k] = s; }
  __float128 f = 1, r2 = sqrtq(2.0Q);
  for (int k = 0; k <= n; k++) { a[k] = q[k] * f; f /= r2; }
  qc lead = a[n];
  for (int k = 0; k <= n; k++) a[k] /= lead;
  for (int k = 0; k < n; k++) {
    qc z; __real__ z = creall(zl[k]); __imag__ z = cimagl(zl[k]);
    for (int t = 0; t < 80; t++) {
      qc pv = 1, dv = 0; for (int i = n - 1; i >= 0; i--) { dv = dv * z + pv; pv = pv * z + a[i]; }
      if (cabsq(dv) == 0) break;
      qc dz = pv / dv; z -= dz;
      if (cabsq(dz) < 1e-33Q) break;
    }
    zq[k] = z;
  }
  for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
    if (cabsq(zq[i] - zq[j]) > 1e-6Q) continue;
    qc z = (zq[i] + zq[j]) / 2;
    for (int t = 0; t < 60; t++) {
      qc d1 = 0, d2 = 0;
      for (int k = n; k >= 1; k--) { d2 = d2 * z + d1; d1 = d1 * z + (__float128)k * (k == n ? 1 : a[k]); }
      if (cabsq(d2) == 0) break;
      qc dz = d1 / d2; z -= dz;
      if (cabsq(dz) < 1e-33Q) break;
    }
    zq[i] = zq[j] = z;
    dbl_refined++;
  }
  for (int k = 0; k < n; k++) {
    __float128 t = -atan2q(cimagq(zq[k]), crealq(zq[k])) / (2 * M_PIq);
    th[k] = t - floorq(t);
  }
}

struct grp { long nch, minc, maxc, mind, maxd, minlit, maxlit; u64 minh, maxh; int dens[64]; int ndens; };

static long tot_pairs, tot_double, tot_lit, tot_conf, tot_unres, tot_spur_lit, tot_conf_missed;
static long double max_conf_lderr = 0, min_spur_qerr = 1, max_conf_qerr = 0;

static void process_prime(int pi, u64 *js, int nj) {
  PP = prm[pi]; TOP = 1ull << E;
  u64 g = find_gen();
  u64 x = 1;
  for (u64 l = 0; l < N; l++) { logt[x] = (unsigned)l; kof[l] = (unsigned char)deg(x); x = mulmod(x, g); }
  if (x != 1) { fprintf(stderr, "generator error\n"); exit(1); }
  u64 L = 1;
  for (int t = 0; t < nj; t++) { u64 m = N / gcdu(js[t], N); L = L / gcdu(L, m) * m; }
  build_tables(L);
  struct grp G[64]; memset(G, 0, sizeof G);
  for (int t = 0; t < nj; t++) {
    u64 j = js[t], m = N / gcdu(j, N), jj = j / (N / L);
    int di = div_index(m), k = lift_k(m), cls = jclass(j);
    long double cr[20], ci[20]; lc a[20], z[20];
    coeffs_ld(jj, cr, ci);
    int n = roots_ld(cr, ci, a, z);
    long double th[20];
    for (int i = 0; i < n; i++) { long double v = -atan2l(cimagl(z[i]), creall(z[i])) / TWO_PI; th[i] = v - floorl(v); }
    int cand_i[200], cand_j[200], cand_q[200]; long long cand_p[200]; long double cand_e[200]; int nc = 0, ndbl = 0;
    long double thr = 1e-10L;
    for (int i = 0; i < n; i++) for (int jx = i + 1; jx < n; jx++) { long double d = th[i] - th[jx]; d -= floorl(d); if (fminl(d, 1 - d) < 1e-7L) thr = 1e-6L; }
    for (int i = 0; i < n; i++) for (int jx = i + 1; jx < n; jx++) {
      long double ph = th[i] - th[jx]; ph -= floorl(ph);
      tot_pairs++;
      if (fminl(ph, 1 - ph) < 1e-7L) { ndbl++; continue; }
      int dn; long long pn; long double er;
      ratcheck(ph, &dn, &pn, &er);
      if (er < thr && nc < 200) { cand_i[nc] = i; cand_j[nc] = jx; cand_q[nc] = dn; cand_p[nc] = pn; cand_e[nc] = er; nc++; }
    }
    tot_double += ndbl;
    int nlit = 0, nconf = 0, nunres = 0; u64 h = 0; int cq[200]; int ncq = 0;
    if (nc) {
      __float128 tq[20];
      roots_q(jj, z, n, tq);
      for (int c = 0; c < nc; c++) {
        __float128 ph = tq[cand_i[c]] - tq[cand_j[c]]; ph -= floorq(ph);
        __float128 qe = fabsq(ph - (__float128)cand_p[c] / cand_q[c]);
        long double qel = (long double)qe;
        int lit = cand_e[c] < 1e-13L;
        nlit += lit;
        if (qel < 1e-25L) {
          nconf++; cq[ncq++] = cand_q[c];
          h += (u64)cand_q[c] * cand_q[c] * 1000003ull + (u64)cand_q[c] * 7919ull;
          if (cand_e[c] > max_conf_lderr) max_conf_lderr = cand_e[c];
          if (qel > max_conf_qerr) max_conf_qerr = qel;
          if (!lit) tot_conf_missed++;
        } else if (qel > 1e-20L) {
          if (qel < min_spur_qerr) min_spur_qerr = qel;
          if (lit || qel < 1e-12L) { tot_spur_lit += lit; fprintf(fhit, "S %d %llu %llu %llu %d %d q=%d p=%lld lderr=%.3Le qerr=%.3Le\n", E, PP, j, m, k, cls, cand_q[c], cand_p[c], cand_e[c], qel); }
        } else {
          nunres++; fprintf(fhit, "U %d %llu %llu %llu %d %d q=%d p=%lld lderr=%.3Le qerr=%.3Le\n", E, PP, j, m, k, cls, cand_q[c], cand_p[c], cand_e[c], qel);
        }
      }
      if (nconf || nlit || nunres) {
        fprintf(fhit, "C %d %llu %llu %llu %d %d lit=%d conf=%d unres=%d dbl=%d dens:", E, PP, j, m, k, cls, nlit, nconf, nunres, ndbl);
        for (int c = 0; c < ncq; c++) fprintf(fhit, " %d", cq[c]);
        fprintf(fhit, "\n");
      }
    }
    tot_lit += nlit; tot_conf += nconf; tot_unres += nunres;
    struct grp *gp = &G[di];
    if (gp->nch == 0) { gp->minc = gp->maxc = nconf; gp->mind = gp->maxd = ndbl; gp->minlit = gp->maxlit = nlit; gp->minh = gp->maxh = h; }
    gp->nch++;
    if (nconf < gp->minc) gp->minc = nconf; if (nconf > gp->maxc) gp->maxc = nconf;
    if (ndbl < gp->mind) gp->mind = ndbl; if (ndbl > gp->maxd) gp->maxd = ndbl;
    if (nlit < gp->minlit) gp->minlit = nlit; if (nlit > gp->maxlit) gp->maxlit = nlit;
    if (h < gp->minh) gp->minh = h; if (h > gp->maxh) gp->maxh = h;
    for (int c = 0; c < ncq; c++) {
      int seen = 0; for (int d = 0; d < gp->ndens; d++) if (gp->dens[d] == cq[c]) seen = 1;
      if (!seen && gp->ndens < 64) gp->dens[gp->ndens++] = cq[c];
    }
  }
  for (int di = 0; di < ndiv; di++) {
    struct grp *gp = &G[di];
    if (!gp->nch) continue;
    u64 m = divs[di];
    fprintf(fgrp, "G %d %llu %llu %d %d %ld conf %ld %ld lit %ld %ld dbl %ld %ld hash %d dens:", E, PP, m, lift_k(m), lift_k(m) ? 1 : (minus1(m) ? 2 : 0), gp->nch, gp->minc, gp->maxc, gp->minlit, gp->maxlit, gp->mind, gp->maxd, gp->minh == gp->maxh);
    for (int d = 0; d < gp->ndens; d++) fprintf(fgrp, " %d", gp->dens[d]);
    fprintf(fgrp, "\n");
  }
  fflush(fgrp); fflush(fhit);
}

static u64 sm_state;
static u64 splitmix(void) { u64 z = (sm_state += 0x9E3779B97F4A7C15ull); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }

static int cmp_pair(const void *a, const void *b) {
  const u64 *x = a, *y = b;
  if (x[0] != y[0]) return x[0] < y[0] ? -1 : 1;
  if (x[1] != y[1]) return x[1] < y[1] ? -1 : 1;
  return 0;
}

static void spot_check(int pi, u64 j) {
  PP = prm[pi]; TOP = 1ull << E;
  u64 g = find_gen();
  u64 x = 1;
  for (u64 l = 0; l < N; l++) { logt[x] = (unsigned)l; kof[l] = (unsigned char)deg(x); x = mulmod(x, g); }
  u64 m = N / gcdu(j, N);
  build_tables(m);
  long double cr[20], ci[20];
  coeffs_ld(j / (N / m), cr, ci);
  long double er[20] = {0}, ei[20] = {0};
  long double maxd = 0;
  if (m < N) {
    u64 h = powmod(g, N / m);
    u64 *pw = malloc(m * sizeof(u64)); u64 y = 1;
    for (u64 r = 0; r < m; r++) { pw[r] = y; y = mulmod(y, h); }
    u64 jj = j / (N / m);
    for (u64 f = 1; f <= N; f++) {
      u64 v = powmod(f, N / m); u64 r;
      for (r = 0; r < m && pw[r] != v; r++);
      long double ang = TWO_PI * (long double)((jj * r) % m) / m;
      er[deg(f)] += cosl(ang); ei[deg(f)] += sinl(ang);
    }
    free(pw);
  } else {
    lc ser[20]; for (int k = 0; k < E; k++) ser[k] = 0; ser[0] = 1;
    for (u64 Q = 2; Q < (1ull << (E - 1)) * 2 && deg(Q) < E; Q++) {
      int dq = deg(Q), ok = 1;
      for (u64 dv = 2; deg(dv) * 2 <= dq; dv++) if (pmod(Q, dv) == 0) { ok = 0; break; }
      if (!ok) continue;
      long double ang = TWO_PI * (long double)((j * (u64)logt[Q]) % N) / N;
      lc cq = cosl(ang) + I * sinl(ang);
      lc pk[20]; for (int k = 0; k < E; k++) pk[k] = 0;
      lc pw = 1; for (int t = 0; t * dq < E; t++) { pk[t * dq] = pw; pw *= cq; }
      lc nw[20];
      for (int k = 0; k < E; k++) { nw[k] = 0; for (int i = 0; i <= k; i++) nw[k] += ser[i] * pk[k - i]; }
      for (int k = 0; k < E; k++) ser[k] = nw[k];
    }
    for (int k = 0; k < E; k++) { er[k] = creall(ser[k]); ei[k] = cimagl(ser[k]); }
  }
  for (int k = 0; k < E; k++) { long double d = hypotl(er[k] - cr[k], ei[k] - ci[k]); if (d > maxd) maxd = d; }
  printf("spot e=%d P=%llu j=%llu m=%llu method=%s maxdiff=%.3Le |c_{e-1}|=%.12Lf expect %.12Lf\n", E, PP, j, m, m < N ? "power" : "euler", maxd, hypotl(cr[E - 1], ci[E - 1]), powl(2.0L, (E - 2) / 2.0L));
}

int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: hd e mode outprefix [nsample|lo hi]\n"); return 1; }
  E = atoi(argv[1]); N = (1ull << E) - 1;
  const char *mode = argv[2];
  build_primes(); factor_n();
  logt = malloc((N + 2) * sizeof(unsigned)); kof = malloc(N + 2);
  fprintf(stderr, "e=%d N=%llu primes=%d\n", E, N, np);
  if (!strcmp(mode, "check")) {
    u64 js[8]; int nj = 0;
    for (u64 j = 1; j < N && nj < 3; j++) if (jclass(j) == 1 && j < N - j) js[nj++] = j;
    for (u64 j = 1; j < N && nj < 6; j++) if (jclass(j) == 2 && j < N - j) js[nj++] = j;
    js[nj++] = 1; js[nj++] = 12345 % N ? 12345 % N : 1;
    for (int t = 0; t < nj; t++) spot_check((int)(t * 97 % np), js[t]);
    return 0;
  }
  char fn[512];
  snprintf(fn, sizeof fn, "%s.grp", argv[3]); fgrp = fopen(fn, "w");
  snprintf(fn, sizeof fn, "%s.hit", argv[3]); fhit = fopen(fn, "w");
  int lo = 0, hi = np;
  if (!strcmp(mode, "sample")) {
    long ns = atol(argv[4]);
    sm_state = 20261216ull;
    u64 *S = malloc(ns * 2 * sizeof(u64)); long have = 0;
    while (have < ns) {
      u64 r1 = splitmix(), r2 = splitmix();
      u64 p = r1 % np, j = 1 + r2 % (N - 1);
      if (jclass(j) != 0) continue;
      if (j > N - j) j = N - j;
      int dup = 0; for (long t = 0; t < have; t++) if (S[2 * t] == p && S[2 * t + 1] == j) { dup = 1; break; }
      if (dup) continue;
      S[2 * have] = p; S[2 * have + 1] = j; have++;
    }
    qsort(S, have, 2 * sizeof(u64), cmp_pair);
    u64 js[200]; long t = 0;
    while (t < have) {
      int nj = 0; u64 p = S[2 * t];
      while (t < have && S[2 * t] == p && nj < 200) js[nj++] = S[2 * t++ + 1];
      process_prime((int)p, js, nj);
    }
  } else {
    if (argc > 5) { lo = atoi(argv[4]); hi = atoi(argv[5]); }
    int want = !strcmp(mode, "all") ? -1 : !strcmp(mode, "lift") ? 1 : 2;
    u64 *js = malloc(N * sizeof(u64)); int nj = 0;
    for (u64 j = 1; j < N - j; j++) if (want == -1 || jclass(j) == want) js[nj++] = j;
    fprintf(stderr, "reps per prime %d, primes %d..%d\n", nj, lo, hi);
    for (int pi = lo; pi < hi; pi++) process_prime(pi, js, nj);
  }
  fprintf(stderr, "pairs %ld double %ld lit %ld conf %ld unres %ld spurious_lit %ld conf_missed_by_lit %ld\n", tot_pairs, tot_double, tot_lit, tot_conf, tot_unres, tot_spur_lit, tot_conf_missed);
  fprintf(stderr, "max_conf_lderr %.3Le max_conf_qerr %.3Le min_spur_qerr %.3Le\n", max_conf_lderr, max_conf_qerr, min_spur_qerr);
  fprintf(stderr, "dbl_refined %ld weil_fail %ld max_weil %.3Le l1_fail %ld max_l1 %.3Le dk_slow %ld\n", dbl_refined, weil_fail, max_weil, l1_fail, max_l1, dk_slow);
  return 0;
}
