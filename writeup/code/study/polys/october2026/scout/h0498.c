#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64;
typedef unsigned __int128 u128;
static int issq(u128 v){ u128 r=(u128)sqrtl((long double)v); while(r*r>v) r--; while((r+1)*(r+1)<=v) r++; return r*r==v; }
int main(int argc,char**argv){
  u64 LIM=strtoull(argv[1],0,10);
  u64 sq=(u64)sqrt((double)LIM)+1;
  char *s=calloc(sq+1,1); int *bp=malloc(sizeof(int)*sq); int nb=0;
  for(u64 i=2;i<=sq;i++) if(!s[i]){bp[nb++]=i; for(u64 j=i*i;j<=sq;j+=i) s[j]=1;}
  u64 SEG=1<<24; char *seg=malloc(SEG);
  u64 w[4]={0,0,0,0}; int have=0; long found=0, quads=0;
  for(u64 lo=2; lo<=LIM; lo+=SEG){
    u64 hi=lo+SEG-1; if(hi>LIM) hi=LIM;
    memset(seg,0,SEG);
    for(int i=0;i<nb;i++){ u64 p=bp[i]; if(p*p>hi) break; u64 st=((lo+p-1)/p)*p; if(st<p*p) st=p*p; for(u64 j=st;j<=hi;j+=p) seg[j-lo]=1; }
    for(u64 x=lo;x<=hi;x++) if(!seg[x-lo]){
      w[0]=w[1]; w[1]=w[2]; w[2]=w[3]; w[3]=x; have++;
      if(have>=4){ quads++;
        u128 v1=(u128)w[0]*w[3]+(u128)w[1]*w[2];
        if(issq(v1)){ printf("ps+qr square: %llu %llu %llu %llu \n",w[0],w[1],w[2],w[3]); found++; }
      }
    }
  }
  printf("quads=%ld found=%ld\n",quads,found);
}
