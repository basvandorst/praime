#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static int dg(long g){ return 63-__builtin_clzl(g); }
int main(int argc,char**argv){ for(int n=atoi(argv[1]);n<=atoi(argv[2]);n++){ int m=n-2; long M=1L<<m; char fn[64]; uint32_t *A=malloc(M*4); double *S=malloc(M*8);
  snprintf(fn,64,"data/A_%d.bin",n); FILE*f=fopen(fn,"rb"); if(fread(A,4,M,f)){} fclose(f);
  snprintf(fn,64,"data/S_%d.bin",n); f=fopen(fn,"rb"); if(fread(S,8,M,f)){} fclose(f);
  double sa[40]={0},ss[40]={0}; for(long g=1;g<M;g++){sa[dg(g)]+=A[g];ss[dg(g)]+=S[g];}
  double s1=0,s2=0,s3=0,s4=0,sm=0; long c=0;
  for(long g=1;g<M;g++){ double cc=sa[dg(g)]/ss[dg(g)]; double mu=cc*S[g]; double r=(A[g]-mu)/sqrt(mu); s1+=r;s2+=r*r;s3+=r*r*r;s4+=r*r*r*r; sm+=mu; c++; }
  double mean=s1/c, var=s2/c-mean*mean, sk=(s3/c-3*mean*s2/c+2*mean*mean*mean)/pow(var,1.5), ku=(s4/c)/(var*var)-3;
  double mbar=sm/c;
  printf("n %d var %.4f skew %.4f kurt %.4f  skew*sqrt(Mbar/2) %.3f  (Mbar %.1f)\n",n,var,sk,ku,sk*sqrt(mbar/2),mbar); free(A); free(S); }
  return 0; }
