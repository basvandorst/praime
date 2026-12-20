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
int main(int argc,char**argv){ int D=atoi(argv[1]);
  for(int d=1; d<=D; d++){ u64 cap=1ull<<d; u64 *bs=sieve_bits(d); u64 c=0;
    for(u64 l=0;l<cap;l++) c+=(bs[l>>6]>>(l&63))&1; irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 l=0;l<cap;l++) if((bs[l>>6]>>(l&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|l; free(bs);
    char fn[64]; snprintf(fn,64,"data/irr_%d.txt",d); FILE*f=fopen(fn,"w"); for(u64 i=0;i<nirr[d];i++) fprintf(f,"%llu\n",(unsigned long long)irrlist[d][i]); fclose(f); }
  return 0; }
