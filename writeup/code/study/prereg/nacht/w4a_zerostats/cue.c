#include "stats.h"
typedef unsigned long long u64;
static u64 sx[4];
static u64 rotl(u64 x,int k){ return (x<<k)|(x>>(64-k)); }
static u64 nxt(void){ u64 r=rotl(sx[1]*5,7)*9, t=sx[1]<<17; sx[2]^=sx[0]; sx[3]^=sx[1]; sx[1]^=sx[2]; sx[0]^=sx[3]; sx[2]^=t; sx[3]=rotl(sx[3],45); return r; }
static double unif(void){ return ((nxt()>>11)+0.5)*(1.0/9007199254740992.0); }

static int sample(int N,double *x){
  double complex P[NMAXN+2], Q[NMAXN+2]; P[0]=1; int k;
  for(k=0;k<N;k++){
    double complex al;
    double ph=TWOPI*unif();
    if(k==N-1) al=cexp(I*ph); else { double t=1-pow(unif(),1.0/(N-k-1)); al=sqrt(t)*cexp(I*ph); }
    for(int i=0;i<=k+1;i++){ double complex a= i>=1 ? P[i-1] : 0; double complex b= i<=k ? conj(P[k-i]) : 0; Q[i]=a-conj(al)*b; }
    for(int i=0;i<=k+1;i++) P[i]=Q[i];
  }
  double complex z[NMAXN];
  for(int j=0;j<N;j++) z[j]=0.9*cexp(I*(0.4+TWOPI*j/N));
  for(int it=0;it<2000;it++){
    double mv=0;
    for(int j=0;j<N;j++){
      double complex pv=P[N]; for(int i=N-1;i>=0;i--) pv=pv*z[j]+P[i];
      double complex den=P[N]; for(int l=0;l<N;l++) if(l!=j) den*=(z[j]-z[l]);
      double complex dz=pv/den; z[j]-=dz; if(cabs(dz)>mv) mv=cabs(dz);
    }
    if(mv<1e-14) break;
  }
  for(int j=0;j<N;j++){ if(fabs(cabs(z[j])-1)>1e-6) return 0; x[j]=carg(z[j])/TWOPI; }
  return 1;
}

int main(int argc,char**argv){
  int N1=atoi(argv[1]), N2=atoi(argv[2]); long ns=atol(argv[3]); sx[0]=atoll(argv[4])*0x9E3779B97F4A7C15ull+1; sx[1]=0x123456789; sx[2]=0xdeadbeef; sx[3]=0x55555;
  for(int i=0;i<20;i++) nxt();
  double r=sqrt(0.5); long bad=0;
  for(int N=N1;N<=N2;N++) for(long s=0;s<ns;s++){
    double x[NMAXN]; if(!sample(N,x)){ bad++; continue; }
    double complex d=1; for(int j=0;j<N;j++) d*=1-r*cexp(I*TWOPI*x[j]);
    add_zeros(x,N,0,1.0); add_zeros(x,N,1,creal(d*conj(d)));
  }
  FILE *f=fopen(argv[5],"w"); dump_stats(f); fprintf(f,"BAD %ld\n",bad); fclose(f);
  return 0;
}
