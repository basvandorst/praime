#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <quadmath.h>
typedef uint64_t u64;
typedef uint32_t u32;
typedef __float128 f128;

static const f128 S0Q = 3.3315135397083746270915341217767805Q;
static u64 *irrlist[40]; static u64 nirr[40];

static u64 clmul(u64 a,u64 b){ u64 r=0; while(b){ int i=__builtin_ctzll(b); r^=a<<i; b&=b-1; } return r; }
static int deg(u64 a){ return 63-__builtin_clzll(a); }

static u64 *sieve_bits(int d){
  u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
  u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
  for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
    u64 gb=irrlist[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
    for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
  return bs;
}

static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d;
    u64 *bs=sieve_bits(d);
    u64 c=0; for(u64 low=0; low<cap; low++) c+=(bs[low>>6]>>(low&63))&1;
    irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 low=0; low<cap; low++) if((bs[low>>6]>>(low&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|low;
    free(bs);
  }
}

static int n,m,sample;
static u64 *F; static u64 I;
static u32 *hist; static u64 *res;
static u64 *plist; static int *pdeg; static u64 np;
static f128 totw; static u64 nmod, chk, sumB;
static FILE *out;

static u64 count_pairs(u64 d,int dd){
  u64 sq=0;
  for(u64 i=0;i<I;i++){
    u64 f=F[i];
    while(f && deg(f)>=dd) f^=d<<(deg(f)-dd);
    res[i]=f; sq+=2ull*hist[f]+1ull; hist[f]++;
  }
  for(u64 i=0;i<I;i++) hist[res[i]]=0;
  return sq-I;
}

static void rec(u64 start,u64 d,int dd,f128 w){
  u64 h=d*0x9E3779B97F4A7C15ull;
  if(!sample || h%40000ull==7ull){
    u64 B=count_pairs(d,dd);
    nmod++; chk+=B*h; sumB+=B; totw+=w*(f128)B;
    if(sample) fprintf(out,"%llu %d %llu\n",(unsigned long long)d,dd,(unsigned long long)B);
  }
  for(u64 i=start;i<np;i++){
    int e=pdeg[i];
    if(dd+e>m-1) break;
    u64 q=1ull<<e;
    rec(i+1,clmul(d,plist[i]),dd+e,w/(f128)(q-2));
  }
}

int main(int argc,char**argv){
  n=atoi(argv[1]); m=n-2; sample=argc>2;
  int maxd=m-1; if(n/2>maxd) maxd=n/2;
  build_small(maxd);
  u64 *bits=sieve_bits(n);
  u64 N=1ull<<n;
  I=0; for(u64 f=0;f<N;f++) I+=(bits[f>>6]>>(f&63))&1;
  F=malloc(I*8); res=malloc(I*8);
  u64 k=0; for(u64 f=0;f<N;f++) if((bits[f>>6]>>(f&63))&1) F[k++]=f|N;
  free(bits);
  hist=calloc(1ull<<(m-1),sizeof(u32));
  np=0; for(int e=2;e<=m-1;e++) np+=nirr[e];
  plist=malloc(np*8); pdeg=malloc(np*sizeof(int));
  k=0; for(int e=2;e<=m-1;e++) for(u64 i=0;i<nirr[e];i++){ plist[k]=irrlist[e][i]; pdeg[k]=e; k++; }
  char fn[64]; snprintf(fn,sizeof fn,"sample_direct_%d.txt",n);
  if(sample) out=fopen(fn,"w");
  rec(0,1,0,1.0Q);
  if(sample) fclose(out);
  char b1[80],b2[80];
  quadmath_snprintf(b1,80,"%.30Qe",totw); quadmath_snprintf(b2,80,"%.30Qe",S0Q*totw);
  printf("DIRECT n=%d I=%llu moduli %llu checksum %llu sumB %llu\nDIRECT sum_d w_d (sum_r N_r^2 - I) %s\nDIRECT S0 * that %s\n",
    n,(unsigned long long)I,(unsigned long long)nmod,(unsigned long long)chk,(unsigned long long)sumB,b1,b2);
  return 0;
}
