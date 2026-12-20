#include <stdio.h>
#include <stdlib.h>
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
  uint64_t plist[200000]; int pdegl[200000]; int np=0;
  for(int d=1; d<=n-1; d++)
    for(uint64_t f=(1ULL<<d); f<(1ULL<<(d+1)); f++)
      if(pirred(f)){ plist[np]=f; pdegl[np]=d; np++; }

  long double lntail=0;
  for(int d=n; d<=400; d++){
    long double q=powl(2.0L,(long double)d);
    lntail += irrcountl(d)*log1pl((-6.0L*q*q+4.0L*q-1.0L)/powl(q-1.0L,4.0L));
  }
  long double tail=expl(lntail);

  long double tot=0;
  for(uint64_t h=1; h<(1ULL<<n); h++){
    for(uint64_t k=1; k<(1ULL<<n); k++){
      if(k==h) continue;
      long double v=1.0L;
      for(int i=0;i<np;i++){
        uint64_t P=plist[i];
        uint64_t r1=pmod(h,P), r2=pmod(k,P), r3=pmod(h^k,P);
        int nu=1;
        if(r1) nu++;
        if(r2 && r2!=r1) nu++;
        if(r3 && r3!=r1 && r3!=r2) nu++;
        long double q=powl(2.0L,(long double)pdegl[i]);
        v *= (1.0L-(long double)nu/q)/powl(1.0L-1.0L/q,4.0L);
        if(v==0.0L) break;
      }
      tot += v;
    }
  }
  printf("n=%d  Q4_def=%.18Lg   (tail=%.20Lg)\n", n, tot*tail, tail);
  return 0;
}
