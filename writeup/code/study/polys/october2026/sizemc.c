/* Monte Carlo size factor: E[ prod_x q(|P(x)|) ] for P uniform in the ellipsoid sum_x P(x)^2 <= N*rms^2,
 * binomial-basis lattice, q from an exact sieved table (log-linear interpolation).
 * usage: sizemc N d rms samples cholfile qtable */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define MAXD 12
int main(int argc,char**argv){
  int N=atoi(argv[1]), d=atoi(argv[2]); double rms=atof(argv[3]); long S=atol(argv[4]); double SUP= argc>7? atof(argv[7]) : 1e300; long nacc=0;
  long double R[MAXD+1][MAXD+1]; FILE*f=fopen(argv[5],"r"); for(int i=0;i<=d;i++)for(int j=0;j<=d;j++) fscanf(f,"%Lf",&R[i][j]); fclose(f);
  double qv[64],qq[64]; int nq=0; f=fopen(argv[6],"r"); char line[256]; fgets(line,256,f);
  while(fgets(line,256,f)){ double v,q,mm; if(sscanf(line,"%lf %lf %lf",&v,&q,&mm)==3){ qv[nq]=log(v); qq[nq]=q; nq++; } } fclose(f);
  double C[1024][MAXD+1]; for(int x=0;x<N;x++){ C[x][0]=1; for(int j=1;j<=d;j++) C[x][j]= j>x?0: C[x][j-1]*(x-j+1)/j; }
  int k=d+1; double Rad=rms*sqrt((double)N);
  srand48(12345); double mx=-1e300; double *lp=malloc(sizeof(double)*S); long nz=0;
  for(long s=0;s<S;s++){
    double g[MAXD+1],nr=0; for(int i=0;i<k;i++){ double u1=drand48(),u2=drand48(); g[i]=sqrt(-2*log(u1+1e-300))*cos(2*M_PI*u2); nr+=g[i]*g[i]; }
    nr=sqrt(nr); double r=Rad*pow(drand48(),1.0/k); double y[MAXD+1]; for(int i=0;i<k;i++) y[i]=g[i]/nr*r;
    long double b[MAXD+1]; for(int i=k-1;i>=0;i--){ long double t=y[i]; for(int m=i+1;m<k;m++) t-=R[i][m]*b[m]; b[i]=t/R[i][i]; }
    double l=0; int dead=0; double supv=0; for(int x=0;x<N;x++){ long double v=0; for(int j=0;j<=d;j++) v+=b[j]*C[x][j]; double av=fabsl(v); if(av>supv) supv=av; }
    if(supv>SUP){ lp[s]=-1e300; nz++; continue; } nacc++;
    for(int x=0;x<N;x++){ long double v=0; for(int j=0;j<=d;j++) v+=b[j]*C[x][j]; double av=fabsl(v);
      if(av<2){ av=2; } double lv=log(av); double q;
      if(lv<=qv[0]) q=qq[0]; else if(lv>=qv[nq-1]) q=qq[nq-1]*qv[nq-1]/lv; else { int i=0; while(qv[i+1]<lv) i++; double t=(lv-qv[i])/(qv[i+1]-qv[i]); q=qq[i]*(1-t)+qq[i+1]*t; }
      if(q<=0){dead=1;break;} l+=log(q); }
    if(dead){ lp[s]=-1e300; nz++; continue; } lp[s]=l; if(l>mx) mx=l;
  }
  double sum=0; for(long s=0;s<S;s++) if(lp[s]>-1e299) sum+=exp(lp[s]-mx);
  double mean=exp(mx)*sum/(nacc>0?nacc:1);   /* mean over accepted */
  /* contribution of the top 1% and 0.01% of samples */
  printf("N=%d d=%d rms=%g sup=%g samples=%ld accepted=%.3e  size(mean over accepted)=%.4e  (max single %.3e)\n",N,d,rms,SUP,S,(double)nacc/S,mean,exp(mx));
  /* concentration: sort descending, cumulative share of the total hit mass by top fraction */
  int cmp(const void*a,const void*b){ double x=*(double*)a,y=*(double*)b; return x<y?1:x>y?-1:0; }
  qsort(lp,S,sizeof(double),cmp); double tot=0; for(long s=0;s<S;s++) if(lp[s]>-1e299) tot+=exp(lp[s]-mx);
  double fr[]={1e-6,1e-5,1e-4,1e-3,1e-2,1e-1}; double acc=0; long s=0;
  for(int i=0;i<6;i++){ long upto=(long)(fr[i]*S); if(upto<1) upto=1; for(;s<upto;s++) if(lp[s]>-1e299) acc+=exp(lp[s]-mx);
    printf("  top %.0e of body: share of expected hits = %.3f ; size threshold = %.3e\n",fr[i],acc/tot,exp(lp[upto-1])); }
  return 0; }
