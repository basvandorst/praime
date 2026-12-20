#include <stdio.h>
#include <stdlib.h>
#include <time.h>
typedef unsigned __int128 u128;
static int primes[64], np;
static int n, best;
static int fixedp[200];
static int pc(u128 m){ return __builtin_popcountll((unsigned long long)m)+__builtin_popcountll((unsigned long long)(m>>64)); }
static u128 classmask[64][128];
static void dfs(int idx, u128 mask){
  int cnt=pc(mask);
  if(cnt<=best) return;
  if(idx==np || primes[idx]>cnt){ best=cnt; return; }
  int r=primes[idx];
  for(int c=0;c<r;c++){
    u128 m2=mask & ~classmask[idx][c];
    dfs(idx+1,m2);
  }
}
int main(int argc,char**argv){
  int nmax=atoi(argv[1]); double tlim=atof(argv[2]);
  clock_t t0=clock();
  for(n=2;n<=nmax;n++){
    np=0;
    for(int r=2;r<=n-1;r++){int isp=1;for(int d=2;d*d<=r;d++)if(r%d==0){isp=0;break;} if(isp) primes[np++]=r;}
    u128 mask=0;
    for(int j=1;j<=n-1;j++) mask|=((u128)1)<<j;
    int np2=0;
    for(int i=0;i<np;i++){
      int r=primes[i];
      if(n%r==0){ for(int j=1;j<=n-1;j++) if(j%r==0) mask&=~(((u128)1)<<j); }
      else { primes[np2]=r; for(int c=0;c<r;c++){ classmask[np2][c]=0; for(int j=1;j<=n-1;j++) if(j%r==c) classmask[np2][c]|=((u128)1)<<j; } np2++; }
    }
    np=np2;
    best=0;
    dfs(0,mask);
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    printf("n=%d bound=%d t=%.1fs\n",n,best,el); fflush(stdout);
    if(el>tlim) break;
  }
  return 0;
}
