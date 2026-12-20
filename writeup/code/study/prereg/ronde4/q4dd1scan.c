#include <stdio.h>
#include <stdlib.h>
#include <string.h>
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
static int minnorm(uint64_t p, uint64_t r, uint64_t u, int lim){
  int P=pdeg(p), R=pdeg(r);
  for(int N=0; N<=lim; N++){
    long long nx = (N-P>=0)? (1LL<<(N-P+1)) : 1;
    long long ny = (N-R>=0)? (1LL<<(N-R+1)) : 1;
    for(long long ix=0; ix<nx; ix++){
      uint64_t H=pmul(p,(uint64_t)ix);
      if(pdeg(H)>N) continue;
      for(long long iy=0; iy<ny; iy++){
        uint64_t K=pmul(r,(uint64_t)iy);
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

int main(int argc, char **argv){
  int maxdeg = argc>1? atoi(argv[1]) : 14;
  uint64_t cand[1<<14]; int nc=0;
  for(uint64_t f=1; f<(1ULL<<(maxdeg+1)); f++){
    if(f==1){ cand[nc++]=1; continue; }
    if(pdeg(f)>maxdeg) break;
    if(!nolinear(f) || !squarefree(f)) continue;
    cand[nc++]=f;
  }
  static int lo[20][20][20], hi[20][20][20];
  memset(lo,0x3f,sizeof lo);
  for(int i=0;i<nc;i++) for(int j=0;j<nc;j++) for(int k=0;k<nc;k++){
    uint64_t p=cand[i], r=cand[j], u=cand[k];
    int P=pdeg(p), R=pdeg(r), U=pdeg(u);
    if(P+R+U>maxdeg) continue;
    if(P>R||R>U) continue;
    if(pdeg(pgcd(p,r))>0||pdeg(pgcd(p,u))>0||pdeg(pgcd(r,u))>0) continue;
    int d1=minnorm(p,r,u,P+R+U+1);
    if(d1<lo[P][R][U]) lo[P][R][U]=d1;
    if(d1>hi[P][R][U]) hi[P][R][U]=d1;
  }
  for(int P=0;P<=maxdeg;P++) for(int R=P;R<=maxdeg;R++) for(int U=R;U<=maxdeg;U++){
    if(P+R+U>maxdeg) continue;
    if(lo[P][R][U]>1000) continue;
    printf("P=%d R=%d U=%d S=%d  d1 in [%d,%d]  bounds[e2=%d, e1+e2=%d]%s\n",
      P,R,U,P+R+U,lo[P][R][U],hi[P][R][U],R,P+R, lo[P][R][U]!=hi[P][R][U]?"   VARIES":"");
  }
  return 0;
}
