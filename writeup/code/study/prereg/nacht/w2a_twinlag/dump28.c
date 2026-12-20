#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64; typedef uint32_t u32; typedef int64_t i64;
static u64 *irrlist[40]; static u64 nirr[40];
static u64 *sieve_bits(int d){
  u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
  u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
  for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
    u64 gb=irrlist[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
    for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
  return bs;
}
static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){ u64 cap=1ull<<d; u64 *bs=sieve_bits(d); u64 c=0;
    for(u64 l=0;l<cap;l++) c+=(bs[l>>6]>>(l&63))&1; irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 l=0;l<cap;l++) if((bs[l>>6]>>(l&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|l; free(bs); }
}
static void fwht(i64 *a,u64 len){ for(u64 h=1; h<len; h<<=1) for(u64 i=0;i<len;i+=h<<1) for(u64 j=i;j<i+h;j++){ i64 x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; } }
int main(int argc,char**argv){
  int n=atoi(argv[1]); const char *out=argv[2]; int m=n-2; u64 N=1ull<<n, M2=1ull<<m, mask=N-1;
  build_small(n/2);
  u64 *bits=sieve_bits(n);
  u32 *Dbits=calloc((M2+31)/32,4); u64 I=0;
  for(u64 u=0;u<M2;u++){ u64 f=(3ull^(u<<1)^(u<<2))&mask; if((bits[f>>6]>>(f&63))&1){ Dbits[u>>5]|=1u<<(u&31); I++; } }
  free(bits);
  i64 *D=malloc(M2*8); for(u64 u=0;u<M2;u++) D[u]=(Dbits[u>>5]>>(u&31))&1;
  fwht(D,M2); for(u64 u=0;u<M2;u++) D[u]=D[u]*D[u]; fwht(D,M2);
  u64 s=0; int bad=0; for(u64 g=0;g<M2;g++){ if(D[g]%(i64)M2) bad++; D[g]/= (i64)M2; if(g) s+=D[g]; }
  u32 *A=(u32*)D; for(u64 g=0;g<M2;g++) A[g]=(u32)D[g];
  FILE *fo=fopen(out,"wb"); fwrite(A,4,M2,fo); fclose(fo);
  printf("n %d I %llu sumA %llu I(I-1) %llu nonint %d\n",n,(unsigned long long)I,(unsigned long long)s,(unsigned long long)(I*(I-1)),bad);
  return 0; }
