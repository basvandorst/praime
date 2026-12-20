#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static double *R[30]; static long Ms[30];
static int dg(long g){ return 63-__builtin_clzl(g); }
static void ld(int n){ int m=n-2; long M=1L<<m; char fn[64]; uint32_t *A=malloc(M*4); double *S=malloc(M*8);
  snprintf(fn,64,"data/A_%d.bin",n); FILE*f=fopen(fn,"rb"); if(fread(A,4,M,f)){} fclose(f);
  snprintf(fn,64,"data/S_%d.bin",n); f=fopen(fn,"rb"); if(fread(S,8,M,f)){} fclose(f);
  double sa[40]={0},ss[40]={0}; for(long g=1;g<M;g++){sa[dg(g)]+=A[g];ss[dg(g)]+=S[g];}
  R[n]=malloc(M*8); for(long g=0;g<M;g++){ if(!g){R[n][g]=0;continue;} double c=sa[dg(g)]/ss[dg(g)]; R[n][g]=(A[g]-c*S[g])/sqrt(c*S[g]); } Ms[n]=M; free(A); free(S); }
int main(int argc,char**argv){ int gap=atoi(argv[1]); for(int n=12;n<=21;n++) ld(n);
  for(int n=12;n<=20;n++) for(int k=1;k<=2&&n+k<=21;k++){ long M=Ms[n]; double sx=0,sy=0,sxx=0,syy=0,sxy=0; long c=0;
    for(long g=1;g<M;g++){ if(dg(g)>n-2-1-gap) continue; double x=R[n][g], y=R[n+k][g]; sx+=x;sy+=y;sxx+=x*x;syy+=y*y;sxy+=x*y;c++; }
    double cv=sxy/c-sx/c*sy/c, r=cv/sqrt((sxx/c-sx*sx/c/c)*(syy/c-sy*sy/c/c));
    printf("gap %d n %d vs %d  corr %.4f  (N=%ld)\n",gap,n,n+k,r,c); }
  return 0; }
