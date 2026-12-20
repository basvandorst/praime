#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef uint64_t u64;
static u64 P3[40];
static unsigned char *irr[20]; static u64 nir[20];
static void sieve_deg(int n, unsigned char *comp){
  u64 N=P3[n]; memset(comp,0,(N+7)/8);
  for(int e=1;e<=n/2;e++) for(u64 k=0;k<nir[e];k++){
    unsigned char *q=irr[e]+k*(e+1); int s=n-e; u64 cnt=P3[s];
    unsigned char prod[40]; memset(prod,0,sizeof prod); u64 idx=0;
    for(int i=0;i<=e;i++){ prod[i+s]=q[i]; }
    for(int i=0;i<n;i++) idx+=prod[i]*P3[i];
    unsigned char f[40]; memset(f,0,sizeof f);
    for(u64 c=0;c<cnt;c++){
      comp[idx>>3]|=1<<(idx&7);
      if(c+1==cnt) break;
      int j=0; while(f[j]==2){ f[j]=0; for(int i=0;i<=e;i++) if(q[i]){ int p=i+j; if(p>=n) continue; int d=prod[p], nd=(d+q[i])%3; idx+=(long long)(nd-d)*(long long)P3[p]; prod[p]=nd; } j++; }
      f[j]++; for(int i=0;i<=e;i++) if(q[i]){ int p=i+j; if(p>=n) continue; int d=prod[p], nd=(d+q[i])%3; idx+=(long long)(nd-d)*(long long)P3[p]; prod[p]=nd; }
    }
  }
}
static void build_irr(int maxd){
  for(int d=1;d<=maxd;d++){ u64 N=P3[d]; unsigned char *comp=malloc((N+7)/8); sieve_deg(d,comp); u64 c=0;
    for(u64 x=0;x<N;x++) if(!(comp[x>>3]>>(x&7)&1)) c++;
    irr[d]=malloc(c*(d+1)); nir[d]=0;
    for(u64 x=0;x<N;x++) if(!(comp[x>>3]>>(x&7)&1)){ unsigned char *q=irr[d]+nir[d]*(d+1); u64 y=x; for(int i=0;i<d;i++){ q[i]=y%3; y/=3; } q[d]=1; nir[d]++; }
    free(comp); }
}
static void fft3(double complex *a,int m,int inv){
  double complex w=cexp((inv?-1:1)*2*M_PI*I/3), w2=w*w;
  for(int dmn=0;dmn<m;dmn++){ u64 st=P3[dmn], N=P3[m];
    for(u64 base=0;base<N;base+=3*st) for(u64 o=0;o<st;o++){ u64 i0=base+o,i1=i0+st,i2=i1+st; double complex x0=a[i0],x1=a[i1],x2=a[i2];
      a[i0]=x0+x1+x2; a[i1]=x0+w*x1+w2*x2; a[i2]=x0+w2*x1+w*x2; } }
}
int main(int argc,char**argv){
  int n=atoi(argv[1]); const char *out=argv[2]; P3[0]=1; for(int i=1;i<40;i++) P3[i]=P3[i-1]*3;
  build_irr(n/2);
  unsigned char *comp=malloc((P3[n]+7)/8); sieve_deg(n,comp);
  u64 Itot=0; for(u64 x=0;x<P3[n];x++) if(!(comp[x>>3]>>(x&7)&1)) Itot++;
  int m=n-3; u64 M=P3[m];
  double *pw=calloc(M,8); double complex *a=malloc(M*sizeof(double complex)); u64 Icls=0;
  int tn1=1, tn2=(n%2)?2:1;
  for(int c=0;c<8;c++){ int v0=1+(c&1), v1=1+((c>>1)&1), v2=1+((c>>2)&1);
    int y0=v0%3, y1=((v1-tn1)%3+3)%3, y2=((v2-tn2)%3+3)%3;
    int r0=y0, r1, r2;
    r2=((y1+y2-2*y0)%3+3)%3; r2=(r2*2)%3; r1=((y1-y0-r2)%3+3)%3;
    for(u64 u=0;u<M;u++){ unsigned char ud[40]; u64 y=u; for(int i=0;i<m;i++){ ud[i]=y%3; y/=3; }
      u64 idx=0; for(int i=0;i<n;i++){ int d=(i==0?r0:i==1?r1:i==2?r2:0); if(i>=3&&i-3<m) d+=ud[i-3]; if(i>=1&&i-1<m) d+=2*ud[i-1]; idx+=(d%3)*P3[i]; }
      int b=!(comp[idx>>3]>>(idx&7)&1); a[u]=b; Icls+=b; }
    fft3(a,m,0); for(u64 u=0;u<M;u++) pw[u]+=creal(a[u])*creal(a[u])+cimag(a[u])*cimag(a[u]); }
  for(u64 u=0;u<M;u++) a[u]=pw[u]; fft3(a,m,1);
  uint32_t *A=malloc(M*4); double s=0; int bad=0; for(u64 g=0;g<M;g++){ double v=creal(a[g])/M; double r=floor(v+0.5); if(fabs(v-r)>1e-3) bad++; A[g]=(uint32_t)r; if(g) s+=r; }
  FILE *fo=fopen(out,"wb"); fwrite(A,4,M,fo); fclose(fo);
  printf("n %d Itot %llu Icls %llu sumA %.0f sum_c Ic(Ic-1)? see check nonint %d\n",n,(unsigned long long)Itot,(unsigned long long)Icls,s,bad);
  return 0; }
