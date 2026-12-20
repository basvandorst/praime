#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64;
static u64 *irrlist[40]; static u64 nirr[40];
static u64 *sieve_bits(int d){
  u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
  u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
  for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
    u64 gb=irrlist[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
    for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
  return bs;
}
int main(int argc,char**argv){
  int n=atoi(argv[1]);
  for(int d=1; d<=n/2; d++){
    u64 cap=1ull<<d; u64 *bs=sieve_bits(d); u64 c=0;
    for(u64 low=0; low<cap; low++) c+=(bs[low>>6]>>(low&63))&1;
    irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 low=0; low<cap; low++) if((bs[low>>6]>>(low&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|low;
    free(bs);
  }
  u64 N=1ull<<n, *bits=sieve_bits(n), s=0, I=0;
  for(u64 f=1; f<N; f+=2){ if(!((bits[f>>6]>>(f&63))&1)) continue; if(__builtin_popcountll(f)&1) continue; s^=f; I++; }
  if(I&1) s^=N;
  printf("%d %llu %llu\n",n,(unsigned long long)I,(unsigned long long)s);
  return 0;
}
