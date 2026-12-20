#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
typedef unsigned long long u64;
static int deg(u64 a){ return 63-__builtin_clzll(a); }
static u64 pmod(u64 a,u64 p){ int dp=deg(p); while(a && deg(a)>=dp) a^=p<<(deg(a)-dp); return a; }
static u64 mulmod(u64 a,u64 b,u64 p){ u64 r=0; while(b){ if(b&1) r^=a; b>>=1; a<<=1; if(a>>deg(p)&1) a^=p; } return r; }
int main(void){
  u64 Ps[3]={0x13,0x19,0x1f};
  int logt[3][16];
  for(int i=0;i<3;i++){
    u64 g; for(g=2;g<16;g++){ u64 x=1; int k; for(k=1;k<=15;k++){ x=mulmod(x,g,Ps[i]); if(x==1) break; } if(k==15) break; }
    u64 x=1; for(int l=0;l<15;l++){ logt[i][x]=l; x=mulmod(x,g,Ps[i]); }
  }
  for(int n=12;n<=26;n++){
    u64 N=1ull<<n; unsigned char *comp=calloc(N>>3,1);
    for(int e=1;e<=n/2;e++) for(u64 g=1ull<<e; g<(2ull<<e); g++){
      int irr=1; for(u64 h=2; deg(h)*2<=e && h<g; h++) if(pmod(g,h)==0){ irr=0; break; }
      if(!irr) continue;
      int k=n-e; for(u64 m=0;m<(1ull<<k);m++){ u64 f=0,a=g,b=m|(1ull<<k); while(b){ if(b&1) f^=a; b>>=1; a<<=1; } u64 idx=f-N; comp[idx>>3]|=1<<(idx&7); }
    }
    long cnt[3][15]={{0}}; long Icnt=0;
    for(u64 idx=0;idx<N;idx++){ if(comp[idx>>3]>>(idx&7)&1) continue; u64 f=idx|N; Icnt++;
      for(int i=0;i<3;i++) cnt[i][logt[i][pmod(f,Ps[i])]]++; }
    free(comp);
    printf("n %2d I %ld",n,Icnt);
    for(int i=0;i<3;i++){
      double d1=0,d2=0;
      for(int j=1;j<15;j++){ if(j%3==0||j%5==0) continue;
        double complex s=0; for(int r=0;r<15;r++) s+=cnt[i][r]*cexp(2*M_PI*_Complex_I*j*r/15.0);
        double v=creal(s*conj(s))*n*(double)n/(double)N;
        if(j%5==1||j%5==4) d1+=v; else d2+=v; }
      printf("  P%d: %.3f (e1 %.3f e2 %.3f)",i,d1+d2,d1,d2);
    }
    printf("\n"); fflush(stdout);
  }
  return 0;
}
