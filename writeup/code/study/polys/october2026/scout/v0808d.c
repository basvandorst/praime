#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 isqrt_(u64 n){ u64 r=(u64)sqrtl((long double)n); while(r*r>n)r--; while((r+1)*(r+1)<=n)r++; return r; }
int main(int argc,char**argv){
  u64 p=strtoull(argv[1],0,10); long cnt3=0, cnt3a1=0, cntlong=0; int show=argc>2;
  for(u64 a=1; a*(a+1)*(a+1)<=p; a++){
    u64 N=p-a; u64 bhi=isqrt_(N/a); u64 blo=isqrt_(N/(a+1)); if(blo<2)blo=2;
    for(u64 b=blo;b<=bhi;b++){ if(b<=a)continue; if(N%b)continue; u64 c=N/b-a*b; if(c<b){ cnt3++; if(a==1)cnt3a1++; if(show&&a>1)printf("  3dig a=%llu b=%llu c=%llu\n",a,b,c);} }
  }
  u64 B=(u64)powl((long double)p,0.25L)+2;
  for(u64 b=2;b<=B;b++){ int d[80],n=0; u64 x=p; while(x){d[n++]=x%b;x/=b;} int ok=n>=3; for(int i=0;i<n/2;i++) if(d[i]!=d[n-1-i]){ok=0;break;} if(ok){cntlong++; if(show)printf("  long base %llu digits %d\n",b,n);} }
  printf("p=%llu  3-digit reps: %ld (a=1: %ld)  reps with >=5 digits (b<=p^1/4): %ld  total bases=%ld\n",p,cnt3,cnt3a1,cntlong,cnt3+cntlong);
}
