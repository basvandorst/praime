#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64;
#define MAXH 32
int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: vb A0 W D cpblocks h1 h2 ...\n"); return 1; }
  u64 A0=strtoull(argv[1],0,10), W=strtoull(argv[2],0,10); int D=atoi(argv[3]); int cpb=atoi(argv[4]);
  int nh=argc-5; long hs[MAXH]; long Hmax=D; for(int i=0;i<nh;i++){ hs[i]=atol(argv[5+i]); if(hs[i]>Hmax) Hmax=hs[i]; }
  const long B=1L<<22; long L=B+Hmax+1;
  u64 top=A0+W+Hmax+2; u64 sq=(u64)sqrt((double)top)+2;
  unsigned char *sm=calloc(sq+1,1); u64 *pr=malloc((sq/2+10)*8); long np=0;
  for(u64 i=2;i<=sq;i++){ if(!sm[i]){ pr[np++]=i; for(u64 j=i*i;j<=sq;j+=i) sm[j]=1; } }
  unsigned char *comp=malloc(L); double *lam=malloc(L*8), *P=malloc((L+1)*8);
  int *pos=malloc((L/2+16)*sizeof(int)); double *val=malloc((L/2+16)*8);
  double *Rb=calloc(D,8); long double *R=calloc(D,sizeof(long double));
  long double s1[MAXH]={0},s2[MAXH]={0},s3[MAXH]={0},s4[MAXH]={0}, sL=0,sL2=0,slog=0; u64 cnt=0;
  long nblocks=(W+B-1)/B;
  for(long b=0;b<nblocks;b++){
    u64 lo=A0+(u64)b*B; long Bc=B; if(lo+Bc>A0+W) Bc=(long)(A0+W-lo); long Lc=Bc+Hmax+1; u64 hi=lo+Lc;
    memset(comp,0,Lc);
    for(long k=0;k<np;k++){ u64 p=pr[k]; if(p*p>=hi) break; u64 st=((lo+p-1)/p)*p; if(st<p*p) st=p*p; for(u64 j=st;j<hi;j+=p) comp[j-lo]=1; }
    long m=0;
    for(long i=0;i<Lc;i++){ u64 n=lo+i; if(n>=2&&!comp[i]) lam[i]=log((double)n); else lam[i]=0.0; }
    for(long k=0;k<np;k++){ u64 p=pr[k]; if(p*p>=hi) break; double lp=log((double)p); u64 q=p*p; while(q<hi){ if(q>=lo) lam[q-lo]=lp; if(q>hi/p) break; q*=p; } }
    P[0]=0; for(long i=0;i<Lc;i++){ P[i+1]=P[i]+lam[i]; if(lam[i]!=0.0){ pos[m]=(int)i; val[m]=lam[i]; m++; } }
    double bl=0,bl2=0,blog=0; for(long i=0;i<Bc;i++){ bl+=lam[i]; bl2+=lam[i]*lam[i]; }
    for(long i=0;i<Bc;i++) blog+=log((double)(lo+i+1));
    sL+=bl; sL2+=bl2; slog+=blog; cnt+=Bc;
    for(int t=0;t<nh;t++){ long h=hs[t]; double a1=0,a2=0,a3=0,a4=0; double hh=(double)h;
      for(long i=0;i<Bc;i++){ double x=P[i+h]-P[i]-hh; double x2=x*x; a1+=x; a2+=x2; a3+=x2*x; a4+=x2*x2; }
      s1[t]+=a1; s2[t]+=a2; s3[t]+=a3; s4[t]+=a4; }
    memset(Rb,0,D*8);
    for(long i=0;i<m && pos[i]<Bc;i++){ int pi=pos[i]; double vi=val[i]; for(long j=i+1;j<m;j++){ int d=pos[j]-pi; if(d>=D) break; Rb[d]+=vi*val[j]; } }
    for(int d=0;d<D;d++) R[d]+=Rb[d];
    if((b+1)%cpb==0 || b==nblocks-1){
      printf("CP %llu %llu %.12Lf %.12Lf %.12Lf\n",(unsigned long long)A0,(unsigned long long)cnt,sL,sL2,slog);
      for(int t=0;t<nh;t++) printf("H %ld %.10Le %.10Le %.10Le %.10Le\n",hs[t],s1[t],s2[t],s3[t],s4[t]);
      printf("R"); for(int d=1;d<D;d++) printf(" %.6Lf",R[d]); printf("\n"); fflush(stdout);
    }
  }
  return 0; }
