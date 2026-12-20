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
static float *R[40];
int main(int argc,char**argv){ int lo=atoi(argv[1]), hi=atoi(argv[2]); const char *dir=argv[3]; P3[0]=1; for(int i=1;i<40;i++) P3[i]=P3[i-1]*3;
  build_irr(hi-4); float *S=makeS3(hi-3); static int *DG; u64 MM=P3[hi-3]; DG=malloc(MM*4); for(u64 g=0;g<MM;g++) DG[g]=dg3(g);
  for(int n=lo;n<=hi;n++){ int m=n-3; u64 M=P3[m]; char fn[256]; snprintf(fn,256,"%s/A3_%d.bin",dir,n); FILE*f=fopen(fn,"rb"); uint32_t *A=malloc(M*4); if(!f||fread(A,4,M,f)!=M){fprintf(stderr,"A3 %d\n",n);return 1;} fclose(f);
    double sa[40]={0},ss[40]={0}; for(u64 g=1;g<M;g++){ sa[DG[g]]+=A[g]; ss[DG[g]]+=S[g]; }
    R[n]=malloc(M*4); R[n][0]=0; double v=0,s=0; for(u64 g=1;g<M;g++){ double c=sa[DG[g]]/ss[DG[g]]; R[n][g]=(A[g]-c*S[g])/sqrt(c*S[g]); v+=R[n][g]*(double)R[n][g]; s+=R[n][g]; }
    printf("n %d V %.4f\n",n,v/(M-1)-s*s/(M-1)/(M-1)); free(A); }
  static double C[40][40];
  for(int n=lo;n<=hi;n++){ int m=n-3; u64 M=P3[m]; char fn[256]; snprintf(fn,256,"%s/A3_%d.bin",dir,n); FILE*f=fopen(fn,"rb"); uint32_t *A=malloc(M*4); if(fread(A,4,M,f)!=M) return 1; fclose(f);
    double sa[40]={0},ss[40]={0},ta=0,ts=0; for(u64 g=1;g<M;g++){ sa[DG[g]]+=A[g]; ss[DG[g]]+=S[g]; ta+=A[g]; ts+=S[g]; } for(int j=0;j<m;j++) C[n][j]=sa[j]/ss[j];
    printf("n %d cglob %.6e sumS %.10e meanS %.10e c(j)/cglob:",n,ta/ts,ts,ts/(M-1)); for(int j=m-4;j<m;j++) printf(" %.5f",C[n][j]/(ta/ts)); printf("\n"); free(A); }
  for(int a=lo;a<hi;a++) for(int b=a+1;b<=hi && b<=a+5;b++){ u64 M=P3[a-3]; double m1=0,sx=0,sy=0,sxx=0,syy=0,sxy=0,c=M-1;
    for(u64 g=1;g<M;g++){ m1+=sqrt(C[a][DG[g]]*C[b][DG[g]])*S[g]; double x=R[a][g],y=R[b][g]; sx+=x;sy+=y;sxx+=x*x;syy+=y*y;sxy+=x*y; }
    double va=sxx/c-sx*sx/c/c, vb=syy/c-sy*sy/c/c; printf("pair %d %d M1 %.8e VA %.5f VB %.5f corr %.5f\n",a,b,m1/c,va,vb,(sxy/c-sx/c*sy/c)/sqrt(va*vb)); }
  return 0; }
