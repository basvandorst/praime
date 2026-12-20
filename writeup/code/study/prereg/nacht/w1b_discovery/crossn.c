#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static double *R[30]; static long Ms[30];
static void ld(int n){ int m=n-2; long M=1L<<m; char fn[64]; uint32_t *A=malloc(M*4); double *S=malloc(M*8);
  snprintf(fn,64,"data/A_%d.bin",n); FILE*f=fopen(fn,"rb"); if(fread(A,4,M,f)){} fclose(f);
  snprintf(fn,64,"data/S_%d.bin",n); f=fopen(fn,"rb"); if(fread(S,8,M,f)){} fclose(f);
  double sa=0,ss=0; for(long g=1;g<M;g++){sa+=A[g];ss+=S[g];} double c=sa/ss;
  R[n]=malloc(M*8); for(long g=0;g<M;g++) R[n][g]=g?(A[g]-c*S[g])/sqrt(c*S[g]):0; Ms[n]=M; free(A); free(S); }
int main(){ for(int n=12;n<=21;n++) ld(n);
  for(int n=12;n<=20;n++) for(int k=1;k<=2&&n+k<=21;k++){ long M=Ms[n]; double sx=0,sy=0,sxx=0,syy=0,sxy=0; long c=0;
    for(long g=1;g<M;g++){ double x=R[n][g], y=R[n+k][g]; sx+=x;sy+=y;sxx+=x*x;syy+=y*y;sxy+=x*y;c++; }
    double cv=sxy/c-sx/c*sy/c, r=cv/sqrt((sxx/c-sx*sx/c/c)*(syy/c-sy*sy/c/c));
    printf("n %d vs %d  corr %.4f  (N=%ld, 1/sqrtN=%.4f)\n",n,n+k,r,c,1/sqrt(c)); }
  return 0; }
