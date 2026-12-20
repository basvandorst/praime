#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "q4dpoly.h"

static int m;
static long double *A, *W;
static uint64_t *prl;
static int *prd, npr;
static long double sumZ1, sumZ2;
static long long nodes;

static long double irrcountl(int d){
  long double s=0;
  for(int e=1;e<=d;e++){
    if(d%e) continue;
    int mu=1,x=e;
    for(int q=2;q*q<=x;q++){ if(x%q) continue; x/=q; if(x%q==0){mu=0;break;} mu=-mu; }
    if(mu && x>1) mu=-mu;
    if(!mu) continue;
    s += (long double)mu*powl(2.0L,(long double)(d/e));
  }
  return s/(long double)d;
}

static void fwht(long double *a, int M){
  long long n = 1LL<<M;
  for(long long len=1; len<n; len<<=1)
    for(long long i=0;i<n;i+=(len<<1))
      for(long long j=i;j<i+len;j++){
        long double u=a[j], v=a[j+len];
        a[j]=u+v; a[j+len]=u-v;
      }
}

static void fill(uint64_t e, int M){
  long long n = 1LL<<M;
  uint64_t v=0;
  for(long long i=0;i<n;i++){
    if(i) v ^= e << __builtin_ctzll((unsigned long long)i);
    long long x = i ^ (i>>1);
    W[x] = A[v];
  }
}

static long double z1(uint64_t e, int degE){
  int M = m - degE;
  if(M < 2) return 0.0L;
  fill(e,M);
  fwht(W,M);
  long long n=1LL<<M;
  for(long long i=0;i<n;i++) W[i]*=W[i];
  fwht(W,M);
  uint64_t eP = pmul(e,7ULL);
  long long nj = 1LL<<(M-2);
  uint64_t va=0, vb=0;
  long double acc=0;
  for(long long i=0;i<nj;i++){
    if(i){ int b=__builtin_ctzll((unsigned long long)i); va ^= eP<<b; vb ^= 7ULL<<b; }
    acc += (long double)A[va]*(long double)W[vb];
  }
  return acc/powl(2.0L,(long double)M);
}

static long double z2(uint64_t e, int degE){
  int M = m - degE - 2;
  if(M < 1) return 0.0L;
  uint64_t eP = pmul(e,7ULL);
  fill(eP,M);
  fwht(W,M);
  long long n=1LL<<M;
  for(long long i=0;i<n;i++) W[i]*=W[i];
  fwht(W,M);
  uint64_t v=0;
  long double acc=0;
  for(long long i=0;i<n;i++){
    if(i) v ^= eP << __builtin_ctzll((unsigned long long)i);
    long long x = i ^ (i>>1);
    acc += (long double)A[v]*(long double)W[x];
  }
  return acc/powl(2.0L,(long double)M);
}

static long double deltaof(int d){
  long double q=powl(2.0L,(long double)d);
  long double al=(q-2.0L)/(q-4.0L), be=(q-1.0L)/(q-4.0L);
  return be/(al*al*al) - 1.0L;
}

static void dfs(int start, uint64_t e, long double dl, int degE){
  nodes++;
  sumZ1 += dl*z1(e,degE);
  sumZ2 += dl*z2(e,degE);
  for(int i=start;i<npr;i++){
    if(degE + prd[i] > m-1) break;
    dfs(i+1, pmul(e,prl[i]), dl*deltaof(prd[i]), degE+prd[i]);
  }
}

int main(int argc, char **argv){
  int nlo = argc>1? atoi(argv[1]) : 8;
  int nhi = argc>2? atoi(argv[2]) : nlo;

  long double lnC3=0, lnPhi=logl(28.0L/27.0L);
  for(int d=3; d<=400; d++){
    long double q=powl(2.0L,(long double)d);
    long double I=irrcountl(d);
    lnC3 += I*log1pl((-6.0L*q*q+4.0L*q-1.0L)/powl(q-1.0L,4.0L));
    lnPhi += I*log1pl((6.0L*q-3.0L)/((q-4.0L)*q*q));
  }
  long double C3=expl(lnC3), Phi=expl(lnPhi);
  printf("C3 = %.21Lg\nPhi = %.21Lg\n64*C3 = %.21Lg\n64*C3*Phi = %.21Lg\n", C3, Phi, 64.0L*C3, 64.0L*C3*Phi);
  for(int n=nlo;n<=nhi;n++){
  m = n-2;
  long long N = 1LL<<m;

  unsigned char *comp = calloc(N,1);
  A = malloc(sizeof(long double)*N);
  W = malloc(sizeof(long double)*N);
  prl = malloc(sizeof(uint64_t)*N/4+64);
  prd = malloc(sizeof(int)*(N/4+64));
  if(!comp||!A||!W||!prl||!prd){ printf("alloc fail\n"); return 1; }
  for(long long i=0;i<N;i++) A[i]=1.0;
  A[0]=0.0;
  npr=0;
  for(int d=1; d<=m-1; d++){
    long double q=powl(2.0L,(long double)d);
    long double al=(q-2.0L)/(q-4.0L);
    long double alpha = al;
    for(uint64_t f=(1ULL<<d); f<(1ULL<<(d+1)) && (long long)f<N; f++){
      if(comp[f]) continue;
      if(d>=3){ prl[npr]=f; prd[npr]=d; npr++; }
      uint64_t v=0;
      long long nn = 1LL<<(m-d);
      for(long long i=1;i<nn;i++){
        v ^= f << __builtin_ctzll((unsigned long long)i);
        comp[v]=1;
        if(d>=3) A[v]*= alpha;
      }
    }
  }
  free(comp);

  sumZ1=0; sumZ2=0; nodes=0;
  dfs(0,1ULL,1.0L,0);
  long double T = (384.0L/81.0L)*sumZ1 - (192.0L/81.0L)*sumZ2;
  long double two2m = powl(2.0L,(long double)(2*m));
  long double E = T - two2m*Phi;
  printf("n=%2d m=%2d nodes=%9lld T=%.20Lg Q4=%.18Lg E=%.14Lg Escaled=%.14Lg\n",
     n, m, nodes, T, 64.0L*C3*T, E, E/powl(2.0L,(long double)m));
  fflush(stdout);
  free(A); free(W); free(prl); free(prd);
  }
  return 0;
}
