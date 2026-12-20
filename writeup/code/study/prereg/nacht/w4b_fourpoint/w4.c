#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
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
int main(int argc,char**argv){
  int n=atoi(argv[1]); int m=n-2; u64 N=1ull<<m;
  build_small(n/2);
  u64 *bs=sieve_bits(n); int32_t *W=malloc(N*4); if(!W){ fprintf(stderr,"alloc\n"); return 1; } u64 cnt=0;
  for(u64 u=0;u<N;u++){ u64 l=3^(u<<1)^(u<<2); int b=(bs[l>>6]>>(l&63))&1; W[u]=b; cnt+=b; }
  free(bs);
  for(u64 h=1;h<N;h<<=1) for(u64 i=0;i<N;i+=2*h) for(u64 j=i;j<i+h;j++){ int32_t x=W[j],y=W[j+h]; W[j]=x+y; W[j+h]=x-y; }
  unsigned __int128 s2=0,s4=0;
  for(u64 v=0;v<N;v++){ int64_t w=W[v]; unsigned __int128 w2=(unsigned __int128)(w*w); s2+=w2; s4+=w2*w2; }
  unsigned __int128 I=cnt; unsigned __int128 sumA2=s4/N - I*I; unsigned __int128 rem=s4%N;
  printf("n %d I %llu gate_s2 %s rem %llu sumA2_hi %llu sumA2_lo %llu\n",n,(unsigned long long)cnt,(s2==(unsigned __int128)N*I)?"OK":"FAIL",(unsigned long long)rem,(unsigned long long)(sumA2>>64),(unsigned long long)(sumA2&0xffffffffffffffffull));
  return 0; }
