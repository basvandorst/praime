#ifndef Q4DPOLY_H
#define Q4DPOLY_H
#include <stdint.h>

static int pdeg(uint64_t a){ int d=-1; while(a){ a>>=1; d++; } return d; }

static uint64_t pmul(uint64_t a, uint64_t b){
  uint64_t r=0;
  while(b){ if(b&1) r^=a; a<<=1; b>>=1; }
  return r;
}

static uint64_t pmod(uint64_t a, uint64_t b){
  int db=pdeg(b);
  for(int da=pdeg(a); da>=db; da=pdeg(a)) a ^= b<<(da-db);
  return a;
}

static uint64_t pdivex(uint64_t a, uint64_t b){
  int db=pdeg(b); uint64_t q=0;
  for(int da=pdeg(a); da>=db; da=pdeg(a)){ q ^= 1ULL<<(da-db); a ^= b<<(da-db); }
  return q;
}

static uint64_t pgcd(uint64_t a, uint64_t b){
  while(b){ uint64_t r=pmod(a,b); a=b; b=r; }
  return a;
}

static int pirred(uint64_t f){
  int d=pdeg(f);
  if(d<1) return 0;
  if(!(f&1)) return d==1;
  for(uint64_t g=2; pdeg(g)*2<=d; g++){ if(pdeg(g)<1) continue; if(pmod(f,g)==0) return 0; }
  return 1;
}

static long long irrcount(int d){
  long long s=0;
  for(int e=1; e<=d; e++){
    if(d%e) continue;
    int mu=1, x=e;
    for(int q=2; q*q<=x; q++){
      if(x%q) continue;
      x/=q; if(x%q==0){ mu=0; break; } mu=-mu;
    }
    if(mu && x>1) mu=-mu;
    if(!mu) continue;
    s += (long long)mu * (1LL<<(d/e));
  }
  return s/d;
}
#endif
