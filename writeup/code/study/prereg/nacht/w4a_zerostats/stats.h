#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#define NB 200
#define NNB 100
#define MM 26
#define NCLS 3
#define NMAXN 16
typedef struct {
  double w, w2;
  double h1[NB], pc[NB], nn[NNB], hole[NNB];
  double complex S1[MM];
  double S2[MM], S4[MM], tr4, tr6;
  double sec[NMAXN+1];
  double arcn[4][2], arcn2[4][2];
  double complex T3[13][13];
} St;
static St st[NMAXN+1][NCLS];
static const double TWOPI = 6.283185307179586476925286766559;

static int cmpd(const void *a, const void *b){ double x=*(const double*)a, y=*(const double*)b; return x<y?-1:x>y; }

static void add_zeros(double *x, int N, int cls, double w){
  St *s=&st[N][cls];
  s->w+=w; s->w2+=w*w;
  double y[NMAXN];
  for(int j=0;j<N;j++){ y[j]=x[j]-floor(x[j]); int b=(int)(y[j]*NB); if(b>=NB) b=NB-1; s->h1[b]+=w; }
  for(int j=0;j<N;j++) for(int k=0;k<N;k++) if(j!=k){ double d=y[j]-y[k]; d-=floor(d); int b=(int)(d*NB); if(b>=NB) b=NB-1; s->pc[b]+=w; }
  qsort(y,N,sizeof(double),cmpd);
  for(int j=0;j<N;j++){ double g=(j+1<N? y[j+1]-y[j] : y[0]+1-y[j])*N; int b=(int)(g/4.0*NNB); if(b>=NNB) b=NNB-1; s->nn[b]+=w; }
  double hm=1; for(int j=0;j<N;j++){ double d=fmin(y[j],1-y[j]); if(d<hm) hm=d; }
  { int b=(int)(hm*N/2.0*NNB); if(b>=NNB) b=NNB-1; s->hole[b]+=w; }
  double complex z[NMAXN]; for(int j=0;j<N;j++) z[j]=cexp(I*TWOPI*y[j]);
  for(int m=1;m<MM;m++){ double complex sm=0; for(int j=0;j<N;j++) sm+=cpow(z[j],m); s->S1[m]+=w*sm; double a=creal(sm*conj(sm)); s->S2[m]+=w*a; s->S4[m]+=w*a*a; if(m==1){ s->tr4+=w*a*a; s->tr6+=w*a*a*a; } }
  { double complex sv[MM]; sv[0]=N; for(int m=1;m<MM;m++){ double complex q=0; for(int j=0;j<N;j++) q+=cpow(z[j],m); sv[m]=q; }
    for(int a=1;a<=12;a++) for(int b=a;b<=12;b++) if(a+b<MM) s->T3[a][b]+=w*sv[a]*sv[b]*conj(sv[a+b]); }
  double complex e[NMAXN+1]; e[0]=1; for(int k=1;k<=N;k++) e[k]=0;
  for(int j=0;j<N;j++) for(int k=j+1;k>=1;k--) e[k]+=e[k-1]*z[j];
  for(int k=0;k<=N;k++) s->sec[k]+=w*creal(e[k]*conj(e[k]));
  double wl[4]={0.5,1.0,2.0,4.0};
  for(int a=0;a<4;a++){ double h=wl[a]/N/2; for(int c=0;c<2;c++){ double ctr=c*0.5; int n=0; for(int j=0;j<N;j++){ double d=y[j]-ctr; d-=floor(d); d=fmin(d,1-d); if(d<h) n++; } s->arcn[a][c]+=w*n; s->arcn2[a][c]+=w*n*n; } }
}

static void dump_stats(FILE *f){
  for(int N=1;N<=NMAXN;N++) for(int c=0;c<NCLS;c++){ St *s=&st[N][c]; if(s->w<=0) continue;
    fprintf(f,"G %d %d %.10g %.10g\n",N,c,s->w,s->w2);
    fprintf(f,"H1 %d %d",N,c); for(int b=0;b<NB;b++) fprintf(f," %.10g",s->h1[b]); fprintf(f,"\n");
    fprintf(f,"PC %d %d",N,c); for(int b=0;b<NB;b++) fprintf(f," %.10g",s->pc[b]); fprintf(f,"\n");
    fprintf(f,"NN %d %d",N,c); for(int b=0;b<NNB;b++) fprintf(f," %.10g",s->nn[b]); fprintf(f,"\n");
    fprintf(f,"HO %d %d",N,c); for(int b=0;b<NNB;b++) fprintf(f," %.10g",s->hole[b]); fprintf(f,"\n");
    fprintf(f,"S1 %d %d",N,c); for(int m=1;m<MM;m++) fprintf(f," %.12g %.12g",creal(s->S1[m]),cimag(s->S1[m])); fprintf(f,"\n");
    fprintf(f,"S2 %d %d",N,c); for(int m=1;m<MM;m++) fprintf(f," %.12g",s->S2[m]); fprintf(f,"\n");
    fprintf(f,"S4 %d %d",N,c); for(int m=1;m<MM;m++) fprintf(f," %.12g",s->S4[m]); fprintf(f,"\n");
    fprintf(f,"T3 %d %d",N,c); for(int a=1;a<=12;a++) for(int b=a;b<=12;b++) if(a+b<MM) fprintf(f," %.12g %.12g",creal(s->T3[a][b]),cimag(s->T3[a][b])); fprintf(f,"\n");
    fprintf(f,"TR %d %d %.12g %.12g\n",N,c,s->tr4,s->tr6);
    fprintf(f,"SEC %d %d",N,c); for(int k=0;k<=N;k++) fprintf(f," %.12g",s->sec[k]); fprintf(f,"\n");
    fprintf(f,"ARC %d %d",N,c); for(int a=0;a<4;a++) for(int cc=0;cc<2;cc++) fprintf(f," %.12g %.12g",s->arcn[a][cc],s->arcn2[a][cc]); fprintf(f,"\n");
  }
}
