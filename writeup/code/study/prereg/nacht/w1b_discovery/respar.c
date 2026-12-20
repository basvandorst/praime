#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64;
static int deg(u64 a){ return 63-__builtin_clzll(a); }
static u64 pmod(u64 a,u64 b){ int db=deg(b); while(a && deg(a)>=db) a^=b<<(deg(a)-db); return a; }
static int isirr(u64 f){ int d=deg(f); for(u64 g=2; deg(g)<=d/2; g++) if(!pmod(f,g)) return 0; return 1; }
int main(int argc,char**argv){
  int n=atoi(argv[1]), m=n-2, kmax=atoi(argv[2]); long M=1L<<m; char fn[64];
  snprintf(fn,64,"data/D_%d.bin",n); uint32_t *Db=malloc((M+31)/32*4); FILE*f=fopen(fn,"rb"); if(fread(Db,4,(M+31)/32,f)==0) return 1; fclose(f);
  u64 mask=(1ull<<n)-1;
  for(int k=2;k<=kmax;k++) for(u64 q=(1ull<<k); q<(2ull<<k); q++){
    if(!isirr(q)) continue;
    long cnt[1<<12]={0};
    for(long u=0;u<M;u++) if((Db[u>>5]>>(u&31))&1){ u64 P=(1ull<<n)|((3ull^(u<<1)^(u<<2))&mask); cnt[pmod(P,q)]++; }
    int odd=0; char pat[300]; int L=0;
    for(u64 a=1;a<(1ull<<k);a++){ odd+=cnt[a]&1; if(k<=5) pat[L++]='0'+(cnt[a]&1); }
    pat[L]=0;
    printf("n %d q %llu k %d odd %d/%llu %s\n",n,(unsigned long long)q,k,odd,(unsigned long long)((1ull<<k)-1),pat);
  }
  return 0;
}
