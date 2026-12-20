#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64;
static u64 P3[40]; static unsigned char *irr[20]; static u64 nir[20];
static void sieve_deg(int n, unsigned char *comp){
  u64 N=P3[n]; memset(comp,0,(N+7)/8);
  for(int e=1;e<=n/2;e++) for(u64 k=0;k<nir[e];k++){
    unsigned char *q=irr[e]+k*(e+1); int s=n-e; u64 cnt=P3[s]; unsigned char prod[40]; memset(prod,0,sizeof prod); u64 idx=0;
    for(int i=0;i<=e;i++) prod[i+s]=q[i]; for(int i=0;i<n;i++) idx+=prod[i]*P3[i];
    unsigned char f[40]; memset(f,0,sizeof f);
    for(u64 c=0;c<cnt;c++){ comp[idx>>3]|=1<<(idx&7); if(c+1==cnt) break;
      int j=0; while(f[j]==2){ f[j]=0; for(int i=0;i<=e;i++) if(q[i]){ int p=i+j; if(p>=n) continue; int d=prod[p], nd=(d+q[i])%3; idx+=(long long)(nd-d)*(long long)P3[p]; prod[p]=nd; } j++; }
      f[j]++; for(int i=0;i<=e;i++) if(q[i]){ int p=i+j; if(p>=n) continue; int d=prod[p], nd=(d+q[i])%3; idx+=(long long)(nd-d)*(long long)P3[p]; prod[p]=nd; } } }
}
static void build_irr(int maxd){
  for(int d=1;d<=maxd;d++){ u64 N=P3[d]; unsigned char *comp=malloc((N+7)/8); sieve_deg(d,comp); u64 c=0;
    for(u64 x=0;x<N;x++) if(!(comp[x>>3]>>(x&7)&1)) c++; irr[d]=malloc(c*(d+1)); nir[d]=0;
    for(u64 x=0;x<N;x++) if(!(comp[x>>3]>>(x&7)&1)){ unsigned char *q=irr[d]+nir[d]*(d+1); u64 y=x; for(int i=0;i<d;i++){ q[i]=y%3; y/=3; } q[d]=1; nir[d]++; } free(comp); }
}
static int dg3(u64 g){ int d=-1; int i=0; while(g){ if(g%3) d=i; g/=3; i++; } return d; }
static float *makeS3(int m){ u64 M=P3[m]; float *S=malloc(M*4); for(u64 g=0;g<M;g++) S[g]=1;
  for(int e=2;e<=m-1;e++){ float fac=((double)P3[e]-1)/((double)P3[e]-2); int L=m-e;
    for(u64 k=0;k<nir[e];k++){ unsigned char *q=irr[e]+k*(e+1); unsigned char prod[40]; memset(prod,0,sizeof prod); u64 idx=0; unsigned char f[40]; memset(f,0,sizeof f);
      for(u64 c=0;c<P3[L];c++){ if(c) S[idx]*=fac; if(c+1==P3[L]) break;
        int j=0; while(f[j]==2){ f[j]=0; for(int i=0;i<=e;i++) if(q[i]){ int p=i+j; int d=prod[p], nd=(d+q[i])%3; idx+=(long long)(nd-d)*(long long)P3[p]; prod[p]=nd; } j++; }
        f[j]++; for(int i=0;i<=e;i++) if(q[i]){ int p=i+j; int d=prod[p], nd=(d+q[i])%3; idx+=(long long)(nd-d)*(long long)P3[p]; prod[p]=nd; } } } }
  return S; }
int main(int argc,char**argv){ int hi=atoi(argv[1]); P3[0]=1; for(int i=1;i<40;i++) P3[i]=P3[i-1]*3;
  build_irr(hi-4); float *S=makeS3(hi-3); double t=0; u64 M=P3[hi-3];
  for(u64 g=1;g<M;g++){ t+=S[g]; for(int n=9;n<=hi;n++) if(g+1==P3[n-3]) printf("n %d sumS %.10e meanS %.10e\n",n,t,t/g); }
  return 0; }
