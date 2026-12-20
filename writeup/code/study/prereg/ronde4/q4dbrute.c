#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "q4dpoly.h"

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

int main(int argc, char **argv){
  int n = argc>1? atoi(argv[1]) : 8;
  int m = n-2;
  long long N = 1LL<<m;

  long double lnC3=0;
  for(int d=3; d<=400; d++){
    long double q=powl(2.0L,(long double)d);
    lnC3 += irrcountl(d)*log1pl((-6.0L*q*q+4.0L*q-1.0L)/powl(q-1.0L,4.0L));
  }
  long double C3=expl(lnC3);

  long double *A = malloc(sizeof(long double)*N);
  long double *D = malloc(sizeof(long double)*N);
  unsigned char *d2 = malloc(N);
  for(long long i=0;i<N;i++){ A[i]=1.0L; D[i]=1.0L; }
  for(long long i=0;i<N;i++) d2[i] = (i? (pmod((uint64_t)i,7ULL)==0) : 1);

  for(int d=3; d<=m-1; d++){
    long double q=powl(2.0L,(long double)d);
    long double alpha=(q-2.0L)/(q-4.0L), beta=(q-1.0L)/(q-4.0L);
    long double dd = beta/(alpha*alpha*alpha);
    for(uint64_t f=(1ULL<<d); f<(1ULL<<(d+1)); f++){
      if(!pirred(f)) continue;
      for(uint64_t g=1; ; g++){
        uint64_t x = pmul(f,g);
        if(x >= (uint64_t)N) break;
        A[x] *= alpha; D[x] *= dd;
      }
    }
  }

  long double tot=0;
  for(long long h=1; h<N; h++){
    long double row=0;
    for(long long k=1; k<N; k++){
      if(k==h) continue;
      uint64_t g=pgcd((uint64_t)h,(uint64_t)k);
      uint64_t s=(uint64_t)h^(uint64_t)k;
      long double f2;
      if(d2[g]) f2 = 64.0L/27.0L;
      else if(d2[h]||d2[k]||d2[s]) f2 = 128.0L/81.0L;
      else continue;
      row += A[h]*A[k]*A[s]*D[g]*f2;
    }
    tot += row;
  }
  long double Q4 = 64.0L*C3*tot;
  printf("n=%d m=%d  T=%.20Lg  Q4=%.18Lg\n", n, m, tot, Q4);
  return 0;
}
