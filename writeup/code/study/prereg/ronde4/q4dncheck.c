#include <stdio.h>
#include <stdlib.h>
#include "q4dpoly.h"

static int nolinear(uint64_t f){
  if(!(f&1)) return 0;
  int par=0; for(uint64_t x=f; x; x>>=1) par ^= (x&1);
  return par==1;
}

static int squarefree(uint64_t f){
  uint64_t d=0;
  for(int i=1; i<=pdeg(f); i+=2) if((f>>i)&1) d |= 1ULL<<(i-1);
  if(d==0) return pdeg(f)==0;
  return pdeg(pgcd(f,d))==0;
}

static long long countpairs(uint64_t p, uint64_t r, uint64_t u, int mm){
  int P=pdeg(p), R=pdeg(r);
  long long nx = (P<mm)? (1LL<<(mm-P)) : 1;
  long long ny = (R<mm)? (1LL<<(mm-R)) : 1;
  long long n=0;
  for(long long ix=0; ix<nx; ix++){
    uint64_t H=pmul(p,(uint64_t)ix);
    for(long long iy=0; iy<ny; iy++){
      uint64_t K=pmul(r,(uint64_t)iy);
      uint64_t S=H^K;
      if(S==0 || pmod(S,u)==0) n++;
    }
  }
  return n;
}

static int minnorm(uint64_t p, uint64_t r, uint64_t u, int lim){
  int P=pdeg(p), R=pdeg(r);
  for(int N=0; N<=lim; N++){
    for(uint64_t X=0; X < (1ULL<<((N-P>=0)?(N-P+1):0)); X++){
      uint64_t H=pmul(p,X);
      if(pdeg(H)>N) continue;
      for(uint64_t Y=0; Y < (1ULL<<((N-R>=0)?(N-R+1):0)); Y++){
        uint64_t K=pmul(r,Y);
        if(pdeg(K)>N) continue;
        if(H==0 && K==0) continue;
        uint64_t S=H^K;
        if(pdeg(S)>N) continue;
        if(S!=0 && pmod(S,u)!=0) continue;
        return N;
      }
    }
  }
  return lim+1;
}

int main(void){
  uint64_t cand[4096]; int nc=0;
  for(uint64_t f=1; f<(1ULL<<9); f++){
    if(f==1){ cand[nc++]=1; continue; }
    if(!nolinear(f) || !squarefree(f)) continue;
    cand[nc++]=f;
  }
  printf("candidates=%d\n", nc);
  long long bad=0, tested=0, r2=0;
  for(int i=0;i<nc;i++) for(int j=0;j<nc;j++) for(int k=0;k<nc;k++){
    uint64_t p=cand[i], r=cand[j], u=cand[k];
    int P=pdeg(p), R=pdeg(r), U=pdeg(u);
    if(P+R+U>9) continue;
    if(pdeg(pgcd(p,r))>0||pdeg(pgcd(p,u))>0||pdeg(pgcd(r,u))>0) continue;
    int S=P+R+U;
    int d1=minnorm(p,r,u,S+1);
    int d2=S-d1;
    for(int mm=1; mm<=10; mm++){
      long long got=countpairs(p,r,u,mm);
      int a=mm-d1; if(a<0) a=0;
      int b=mm-d2; if(b<0) b=0;
      long long want=1LL<<(a+b);
      tested++;
      int e1=P,e2=R,e3=U,t;
      if(e1>e2){t=e1;e1=e2;e2=t;} if(e2>e3){t=e2;e2=e3;e3=t;} if(e1>e2){t=e1;e1=e2;e2=t;}
      int reg1 = (e1+e2<=mm) && (e3<=mm);
      if(reg1){
        long long w2 = (2*mm-S>=0)? (1LL<<(2*mm-S)) : -1;
        if(w2>=0 && got!=w2){ printf("REG1 FAIL p=%llu r=%llu u=%llu mm=%d got=%lld want=%lld\n",(unsigned long long)p,(unsigned long long)r,(unsigned long long)u,mm,got,w2); bad++; }
      } else if(e3<=mm-1) r2++;
      if(got!=want){ printf("LAT FAIL p=%llu r=%llu u=%llu mm=%d d1=%d d2=%d got=%lld want=%lld\n",(unsigned long long)p,(unsigned long long)r,(unsigned long long)u,mm,d1,d2,got,want); bad++; if(bad>20) return 1; }
    }
  }
  printf("tested=%lld bad=%lld regime2cases=%lld\n", tested, bad, r2);
  return 0;
}
