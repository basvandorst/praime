#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
static int deg(u64 a){ return 63-__builtin_clzll(a); }
static u64 pmod(u64 a,u64 p){ int dp=deg(p); while(a && deg(a)>=dp) a^=p<<(deg(a)-dp); return a; }
static u64 small[70000]; static int nsmall;
static u64 mods[64]; static int nm;
static uint8_t tab[64][5][256];
static u64 cnt[64][64];
int main(int argc,char**argv){
  int nmin=atoi(argv[1]), nmax=atoi(argv[2]);
  FILE*mf=fopen("moduli.txt","r"); u64 x; while(fscanf(mf,"%llu",(unsigned long long*)&x)==1) mods[nm++]=x; fclose(mf);
  for(int i=0;i<nm;i++) for(int j=0;j<5;j++) for(int b=0;b<256;b++) tab[i][j][b]=(uint8_t)pmod((u64)b<<(8*j),mods[i]);
  int hmax=nmax/2;
  uint8_t *s=calloc(1u<<(hmax+1),1);
  for(u64 f=2; f<(2ull<<hmax); f++){ if(s[f]) continue; int d=deg(f); if(d==0) continue;
    if(d>=2 && (f&1)) small[nsmall++]=f;
    for(u64 g=f, k=1; ; ){ (void)k; break; }
    for(u64 h=1; deg(h)+d<=hmax; h++){ u64 m=0,a=f,b=h; while(b){ if(b&1) m^=a; a<<=1; b>>=1; } if(deg(h)>=1) s[m]=1; }
  }
  free(s);
  for(int n=nmin;n<=nmax;n++){
    u64 nb=1ull<<(n-1), mask=nb-1;
    u64 *bits=calloc(nb/64+1,8);
    for(int i=0;i<nsmall;i++){ u64 g=small[i]; int d=deg(g); if(2*d>n) break;
      int e=n-d; u64 f=(g<<e)^g; u64 c=1ull<<(e>=1?e-1:0);
      if(e==0) c=1;
      for(u64 k=0;;){ u64 idx=(f>>1)&mask; bits[idx>>6]|=1ull<<(idx&63); k++; if(k>=c) break; f^=g<<(1+__builtin_ctzll(k)); }
    }
    memset(cnt,0,sizeof cnt); u64 tot=0;
    for(u64 w=0; w<(nb+63)/64; w++){ u64 z=~bits[w]; if(w==(nb-1)/64 && (nb&63)) z&=(1ull<<(nb&63))-1;
      while(z){ int b=__builtin_ctzll(z); z&=z-1; u64 idx=w*64+b; u64 f=(1ull<<n)|(idx<<1)|1;
        if(!(__builtin_popcountll(f)&1)) continue;
        tot++;
        for(int i=0;i<nm;i++){ u64 r=tab[i][0][f&255]^tab[i][1][(f>>8)&255]^tab[i][2][(f>>16)&255]^tab[i][3][(f>>24)&255]^tab[i][4][(f>>32)&255]; cnt[i][r]++; }
      }
    }
    printf("N %d %llu\n",n,(unsigned long long)tot);
    for(int i=0;i<nm;i++){ int D=deg(mods[i]); printf("M %d %llu",n,(unsigned long long)mods[i]); for(int r=0;r<(1<<D);r++) printf(" %llu",(unsigned long long)cnt[i][r]); printf("\n"); }
    fflush(stdout); free(bits);
  }
  return 0;
}
