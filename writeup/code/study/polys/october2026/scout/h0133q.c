#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64;
#define HS (1<<20)
u64 H[HS];
static inline u64 hh(u64 x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;return x&(HS-1);}
void ins(u64 x){u64 h=hh(x);while(H[h]&&H[h]!=x)h=(h+1)&(HS-1);H[h]=x;}
int has(u64 x){u64 h=hh(x);while(H[h]){if(H[h]==x)return 1;h=(h+1)&(HS-1);}return 0;}
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10); u64 R=1; while((R+1)*(R+1)<=X)R++;
  char*c=calloc(R+2,1); u64*all=malloc(8*400000); int na=0; u64*hp=malloc(8*100000); int nh=0;
  for(u64 i=2;i<=R;i++) if(!c[i]){ for(u64 j=i*i;j<=R;j+=i)c[j]=1;
     u64 w=i*i; ins(w); all[na++]=w; int e=2;
     while(w<=X/i){ w*=i; e++; ins(w); all[na++]=w; hp[nh++]=w; } }
  fprintf(stderr,"prime powers %d, non-square %d\n",na,nh);
  long found=0;
  for(int a=0;a<nh;a++){ long long w=hp[a];
    for(int b=0;b<na;b++){ long long u=all[b]; if(u==w) continue;
      for(int i=0;i<4;i++) for(int j=0;j<4;j++){ if(i==j) continue;
        long long diff=u-w; long long dj=j-i; if(diff%dj) continue; long long d=diff/dj; if(d<=0) continue;
        long long t0=w-(long long)i*d; if(t0<=0) continue; int ok=1;
        for(int k=0;k<4;k++){ long long t=t0+k*d; if(k==i||k==j) continue; if(t>(long long)X||!has(t)){ok=0;break;} }
        if(ok){ printf("AP: %lld %lld %lld %lld (d=%lld)\n",t0,t0+d,t0+2*d,t0+3*d,d); found++; }
      }}}
  fprintf(stderr,"found %ld\n",found);
}
