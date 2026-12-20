// E6: jitter primes p<=X to p*exp(delta*u); enumerate generalized integers <= X; output N(x) on a grid
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static double *lp; static int np; static double LX; static double *vals; static long nv;
static void gen(int s,double v){ vals[nv++]=v; for(int i=s;i<np;i++){ double w=v+lp[i]; if(w>LX) break; gen(i,w);} }
static int cmpd(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return x<y?-1:x>y;}
static uint64_t rs=88172645463325252ULL; static double urand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  double X=atof(argv[1]), delta=atof(argv[2]); rs+=atol(argv[3]);
  long M=(long)(X*1.2)+10; char*c=calloc(M+1,1); lp=malloc(sizeof(double)*M/5+1000); np=0;
  for(long i=2;i<=M;i++) if(!c[i]){ for(long j=i*i;j<=M;j+=i) c[j]=1; double l=log((double)i)+delta*(2*urand()-1); if(l<=log(X)) lp[np++]=l; }
  qsort(lp,np,sizeof(double),cmpd); LX=log(X);
  vals=malloc(sizeof(double)*(long)(X*1.5)+100); nv=0; gen(0,0.0);
  qsort(vals,nv,sizeof(double),cmpd);
  // grid: 4000 log-spaced x from 1e3 to X
  long j=0; for(int k=0;k<=4000;k++){ double lx=log(1e3)+(LX-log(1e3))*k/4000.0; while(j<nv && vals[j]<=lx) j++; printf("%.10f %ld\n",lx,j); }
}
