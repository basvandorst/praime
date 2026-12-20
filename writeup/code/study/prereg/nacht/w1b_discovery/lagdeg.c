#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static double *R[40];
static int dg(long g){ return 63-__builtin_clzl(g); }
static void ld(int n){ int m=n-2; long M=1L<<m; char fn[64]; uint32_t *A=malloc(M*4); double *S=malloc(M*8);
  snprintf(fn,64,"data/A_%d.bin",n); FILE*f=fopen(fn,"rb"); if(fread(A,4,M,f)){} fclose(f);
  snprintf(fn,64,"data/S_%d.bin",n); f=fopen(fn,"rb"); if(fread(S,8,M,f)){} fclose(f);
  double sa[40]={0},ss[40]={0}; for(long g=1;g<M;g++){sa[dg(g)]+=A[g];ss[dg(g)]+=S[g];}
  R[n]=malloc(M*8); R[n][0]=0; for(long g=1;g<M;g++){ double c=sa[dg(g)]/ss[dg(g)]; R[n][g]=(A[g]-c*S[g])/sqrt(c*S[g]); } free(A); free(S); }
int main(int argc,char**argv){ int lo=atoi(argv[1]), hi=atoi(argv[2]), k=atoi(argv[3]); for(int n=lo;n<=hi;n++) ld(n);
  for(int a=lo;a+k<=hi;a++){ printf("(%d,%d) by n-2-deg g:",a,a+k); for(int d=a-3; d>=a-12 && d>=2; d--){ long M0=1L<<d, M1=2L<<d; double sx=0,sy=0,sxx=0,syy=0,sxy=0; long c=0;
    for(long g=M0;g<M1;g++){ double x=R[a][g], y=R[a+k][g]; sx+=x;sy+=y;sxx+=x*x;syy+=y*y;sxy+=x*y;c++; }
    printf(" %d:%.3f",a-2-d,(sxy/c-sx/c*sy/c)/sqrt((sxx/c-sx*sx/c/c)*(syy/c-sy*sy/c/c))); } printf("\n"); }
  return 0; }
