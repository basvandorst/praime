#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
static u64 *irr[40]; static u64 nirr[40];
static u64 *sieve_bits(int d){
  u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
  u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
  for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
    u64 gb=irr[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
    for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
  return bs;
}
static void build_small(int maxd){
  for(int d=1;d<=maxd;d++){ u64 cap=1ull<<d; u64 *bs=sieve_bits(d); u64 c=0;
    for(u64 l=0;l<cap;l++) c+=(bs[l>>6]>>(l&63))&1; irr[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 l=0;l<cap;l++) if((bs[l>>6]>>(l&63))&1) irr[d][nirr[d]++]=(1ull<<d)|l; free(bs); }
}
typedef struct { u64 idx; int32_t val; } Exc;
int main(int argc,char**argv){
  int n=atoi(argv[1]); int m=n-2; u64 N=1ull<<m, Q=N>>2;
  build_small(n/2);
  u64 *bs=sieve_bits(n); u64 *qb[4]; u64 cnt=0;
  for(int j=0;j<4;j++){ qb[j]=calloc(Q/64,8);
    for(u64 x=0;x<Q;x++){ u64 u=x|((u64)j<<(m-2)); u64 l=3^(u<<1)^(u<<2); if((bs[l>>6]>>(l&63))&1){ qb[j][x>>6]|=1ull<<(x&63); cnt++; } } }
  free(bs);
  int16_t *C[4]; Exc *ex[4]; u64 nex[4];
  for(int j=0;j<4;j++){
    int32_t *T=malloc(Q*4); if(!T){ fprintf(stderr,"alloc T\n"); return 1; }
    for(u64 x=0;x<Q;x++) T[x]=(qb[j][x>>6]>>(x&63))&1;
    free(qb[j]);
    for(u64 h=1;h<Q;h<<=1) for(u64 i=0;i<Q;i+=2*h) for(u64 k=i;k<i+h;k++){ int32_t a=T[k],b=T[k+h]; T[k]=a+b; T[k+h]=a-b; }
    u64 ne=0; for(u64 x=0;x<Q;x++) if(T[x]>32767||T[x]<-32767) ne++;
    ex[j]=malloc((ne?ne:1)*sizeof(Exc)); nex[j]=0;
    int16_t *c=(int16_t*)T;
    for(u64 x=0;x<Q;x++){ int32_t t=T[x]; if(t>32767||t<-32767){ ex[j][nex[j]].idx=x; ex[j][nex[j]].val=t; nex[j]++; c[x]=-32768; } else c[x]=(int16_t)t; }
    C[j]=realloc(T,Q*2);
    fprintf(stderr,"quarter %d exceptions %llu\n",j,(unsigned long long)ne);
  }
  u64 p[4]={0,0,0,0}; unsigned __int128 s4=0, s2=0;
  for(u64 x=0;x<Q;x++){ int64_t w[4];
    for(int j=0;j<4;j++){ if(C[j][x]==-32768){ w[j]=ex[j][p[j]].val; p[j]++; } else w[j]=C[j][x]; }
    for(int vt=0;vt<4;vt++){ int64_t s=0; for(int j=0;j<4;j++) s+=(__builtin_popcount(vt&j)&1)?-w[j]:w[j];
      unsigned __int128 s2v=(unsigned __int128)(s*s); s2+=s2v; s4+=s2v*s2v; } }
  unsigned __int128 I=cnt; unsigned __int128 sumA2=s4/N - I*I;
  printf("n %d I %llu gate_s2 %s rem %llu sumA2_hi %llu sumA2_lo %llu\n",n,(unsigned long long)cnt,(s2==(unsigned __int128)N*I)?"OK":"FAIL",(unsigned long long)(s4%N),(unsigned long long)(sumA2>>64),(unsigned long long)(sumA2&0xffffffffffffffffull));
  return 0; }
