#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64; typedef uint32_t u32; typedef int32_t i32;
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
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d; u64 *bs=sieve_bits(d); u64 c=0;
    for(u64 low=0; low<cap; low++) c+=(bs[low>>6]>>(low&63))&1;
    irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 low=0; low<cap; low++) if((bs[low>>6]>>(low&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|low;
    free(bs);
  }
}
static void fwht(double *a,u64 len){
  for(u64 h=1; h<len; h<<=1) for(u64 i=0;i<len;i+=h<<1) for(u64 j=i;j<i+h;j++){ double x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; }
}
int main(int argc,char**argv){
  int n=atoi(argv[1]), m=n-2;
  u64 N=1ull<<n, M2=1ull<<m, mask=N-1;
  int maxd=n/2; if(maxd<1) maxd=1;
  build_small(maxd);
  u64 *bits=sieve_bits(n);
  double *D=malloc(M2*sizeof(double)); u32 *Dbits=calloc((M2+31)/32,4);
  u64 I=0;
  for(u64 u=0;u<M2;u++){ u64 f=(3ull^(u<<1)^(u<<2))&mask; int b=(bits[f>>6]>>(f&63))&1; D[u]=b; I+=b; if(b) Dbits[u>>5]|=1u<<(u&31); }
  free(bits);
  char fn[128];
  snprintf(fn,sizeof fn,"data/D_%d.bin",n); FILE *fo=fopen(fn,"wb"); fwrite(Dbits,4,(M2+31)/32,fo); fclose(fo);
  fwht(D,M2);
  i32 *W=malloc(M2*4); for(u64 u=0;u<M2;u++) W[u]=(i32)(D[u]<0?D[u]-0.5:D[u]+0.5);
  snprintf(fn,sizeof fn,"data/W_%d.bin",n); fo=fopen(fn,"wb"); fwrite(W,4,M2,fo); fclose(fo); free(W);
  for(u64 u=0;u<M2;u++) D[u]=D[u]*D[u];
  fwht(D,M2);
  u32 *A=malloc(M2*4); u64 s=0; int bad=0;
  for(u64 g=0;g<M2;g++){ double v=D[g]/(double)M2; u64 a=(u64)(v+0.5); if((double)a!=v) bad++; A[g]=(u32)a; if(g) s+=a; }
  snprintf(fn,sizeof fn,"data/A_%d.bin",n); fo=fopen(fn,"wb"); fwrite(A,4,M2,fo); fclose(fo);
  printf("n %d I %llu sumA %llu I(I-1) %llu nonint %d\n",n,(unsigned long long)I,(unsigned long long)s,(unsigned long long)(I*(I-1)),bad);
  return 0;
}
