#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64;
typedef long double ld;

static u64 *irrlist[64]; static u64 nirr[64];

static int degree(u64 a){ return a? 63-__builtin_clzll(a) : -1; }

static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
    u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
    for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
      u64 gb=irrlist[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
      for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
    u64 c=0; for(u64 i=0;i<nw;i++) c+=__builtin_popcountll(bs[i]);
    irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 low=0; low<cap; low++) if((bs[low>>6]>>(low&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|low;
    free(bs);
  }
}

static int mobius(int m){
  int s=1;
  for(int p=2;(long)p*p<=m;p++){
    if(m%p) continue;
    m/=p; if(m%p==0) return 0; s=-s;
  }
  if(m>1) s=-s;
  return s;
}

static ld irrcount(int d){
  __int128 s=0;
  for(int e=1;e<=d;e++){
    if(d%e) continue;
    int mu=mobius(e); if(!mu) continue;
    s += (__int128)mu * ((__int128)1<<(d/e));
  }
  return (ld)(s/d);
}

static ld tail_log(int from, int to){
  ld s=0;
  for(int d=from; d<=to; d++){
    ld q=powl(2.0L,(ld)d);
    s += irrcount(d)*(log1pl(-4.0L/q) - 4.0L*log1pl(-1.0L/q));
  }
  return s;
}

static u64 pmod(u64 f, u64 g, int dg){
  for(;;){ int df=degree(f); if(df<dg) return f; f^=g<<(df-dg); }
}

static u64 plist[200000]; static int pdegl[200000]; static ld pfac[200000][5]; static int np;
static u64 nuhist[6];

int main(int argc, char**argv){
  int n=atoi(argv[1]);
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  build_small(n-1);
  for(int d=1; d<=n-1; d++){
    ld q=powl(2.0L,(ld)d);
    ld den=powl(1.0L-1.0L/q,4.0L);
    for(u64 i=0;i<nirr[d];i++){
      plist[np]=irrlist[d][i]; pdegl[np]=d;
      for(int nu=1;nu<=4;nu++) pfac[np][nu]=(1.0L-(ld)nu/q)/den;
      np++;
    }
  }
  printf("n %d  primes of degree <= %d : %d\n", n, n-1, np);

  u64 N=1ull<<n;
  for(int D=2; D<=n-1; D++){
    int lim=np; while(lim>0 && pdegl[lim-1]>D) lim--;
    for(int i=0;i<6;i++) nuhist[i]=0;
    ld sum=0; u64 nz=0;
    for(u64 h=1;h<N;h++) for(u64 k=1;k<N;k++){
      if(k==h) continue;
      ld prod=1.0L;
      for(int i=0;i<lim;i++){
        int dg=pdegl[i]; u64 P=plist[i];
        u64 r[4]; r[0]=0; r[1]=pmod(h,P,dg); r[2]=pmod(k,P,dg); r[3]=pmod(h^k,P,dg);
        int nu=0;
        for(int x=0;x<4;x++){ int seen=0; for(int y=0;y<x;y++) if(r[y]==r[x]) seen=1; if(!seen) nu++; }
        nuhist[nu]++;
        prod*=pfac[i][nu];
        if(prod==0.0L) break;
      }
      if(prod!=0.0L) nz++;
      sum+=prod;
    }
    ld tl=expl(tail_log(D+1>3?D+1:3,60));
    printf("  D %2d  raw %.18Lg  completed %.18Lg  nonzero %llu  nu1 %llu nu2 %llu nu3 %llu nu4 %llu\n",
      D, sum, sum*tl, (unsigned long long)nz,
      (unsigned long long)nuhist[1],(unsigned long long)nuhist[2],(unsigned long long)nuhist[3],(unsigned long long)nuhist[4]);
    fflush(stdout);
  }
  clock_gettime(CLOCK_MONOTONIC,&t1);
  printf("seconds %.2f\n",(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec));
  return 0;
}
