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

#define MD 20
static uint64_t *lst[MD+1]; static int cnt[MD+1];

int main(int argc, char **argv){
  int MAX = argc>1? atoi(argv[1]) : 16;
  for(int d=0; d<=MD; d++){ lst[d]=malloc(sizeof(uint64_t)*200000); cnt[d]=0; }
  lst[0][cnt[0]++]=1;
  for(uint64_t f=2; f<(1ULL<<(MAX+1)); f++){
    int d=pdeg(f); if(d>MAX) break;
    if(!nolinear(f) || !squarefree(f)) continue;
    lst[d][cnt[d]++]=f;
  }
  for(int P=0;P<=MAX;P++) for(int R=P;R<=MAX;R++) for(int U=R;U<=MAX;U++){
    if(P+R+U>MAX) continue;
    if(!cnt[P]||!cnt[R]||!cnt[U]) continue;
    int lo=1000, hi=-1; long long ntr=0;
    for(int i=0;i<cnt[P];i++) for(int j=0;j<cnt[R];j++){
      if(pdeg(pgcd(lst[P][i],lst[R][j]))>0) continue;
      for(int k=0;k<cnt[U];k++){
        uint64_t p=lst[P][i], r=lst[R][j], u=lst[U][k];
        if(pdeg(pgcd(p,u))>0||pdeg(pgcd(r,u))>0) continue;
        int d1=minnorm(p,r,u,P+R+U+1);
        if(d1<lo) lo=d1; if(d1>hi) hi=d1; ntr++;
      }
    }
    if(!ntr) continue;
    printf("P=%2d R=%2d U=%2d S=%2d n=%6lld d1=[%d,%d] e2=%d e1+e2=%d half=%d%s\n",
      P,R,U,P+R+U,ntr,lo,hi,R,P+R,(P+R+U)/2, lo!=hi?"  VARIES":"");
  }
  return 0;
}
