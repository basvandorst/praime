#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static double *R[30];
static int dg(long g){ return 63-__builtin_clzl(g); }
static long pm(long a,long b){ int db=dg(b); while(a && dg(a)>=db) a^=b<<(dg(a)-db); return a; }
static void ld(int n){ int m=n-2; long M=1L<<m; char fn[64]; uint32_t *A=malloc(M*4); double *S=malloc(M*8);
  snprintf(fn,64,"data/A_%d.bin",n); FILE*f=fopen(fn,"rb"); if(fread(A,4,M,f)){} fclose(f);
  snprintf(fn,64,"data/S_%d.bin",n); f=fopen(fn,"rb"); if(fread(S,8,M,f)){} fclose(f);
  double sa[40]={0},ss[40]={0}; for(long g=1;g<M;g++){sa[dg(g)]+=A[g];ss[dg(g)]+=S[g];}
  R[n]=malloc(M*8); for(long g=0;g<M;g++){ if(!g){R[n][g]=0;continue;} double c=sa[dg(g)]/ss[dg(g)]; R[n][g]=(A[g]-c*S[g])/sqrt(c*S[g]); } free(A); free(S); }
static double corr(int a,int b,long M,int cls){ double sx=0,sy=0,sxx=0,syy=0,sxy=0; long c=0;
  for(long g=1;g<M;g++){ long h=(g<<1)^(g<<2); long r=pm(h,7); if(cls==0 && r) continue; if(cls==1 && !r) continue; double x=R[a][g], y=R[b][g]; sx+=x;sy+=y;sxx+=x*x;syy+=y*y;sxy+=x*y;c++; }
  double cv=sxy/c-sx/c*sy/c; return cv/sqrt((sxx/c-sx*sx/c/c)*(syy/c-sy*sy/c/c)); }
int main(int argc,char**argv){ int lo=atoi(argv[1]); for(int n=lo;n<=21;n++) ld(n); long M=1L<<(lo-2);
  for(int cls=-1;cls<=1;cls++){ printf("class %s (h mod t^2+t+1 %s)\n",cls<0?"all":cls?"nonzero":"zero",cls<0?"any":cls?"!=0":"=0");
  for(int a=lo;a<=21;a++){ printf("%2d:",a); for(int b=lo;b<=21;b++) printf(" %6.3f",corr(a,b,M,cls)); printf("\n"); } }
  return 0; }
