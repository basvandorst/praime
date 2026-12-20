#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static int dg(long g){ return 63-__builtin_clzl(g); }
static long pm(long a,long b){ int db=dg(b); while(a && dg(a)>=db) a^=b<<(dg(a)-db); return a; }
int main(int argc,char**argv){
  for(int n=atoi(argv[1]); n<=atoi(argv[2]); n++){ int m=n-2; long M=1L<<m; char fn[64];
    uint32_t *A=malloc(M*4); double *S=malloc(M*8);
    snprintf(fn,64,"data/A_%d.bin",n); FILE*f=fopen(fn,"rb"); if(fread(A,4,M,f)){} fclose(f);
    snprintf(fn,64,"data/S_%d.bin",n); f=fopen(fn,"rb"); if(fread(S,8,M,f)){} fclose(f);
    double sa[40]={0},ss[40]={0}; for(long g=1;g<M;g++){sa[dg(g)]+=A[g];ss[dg(g)]+=S[g];}
    double sx[8]={0},sxx[8]={0},sxy[8]={0},sy=0,syy=0; long c=0;
    for(long g=1;g<M;g++){ double cc=sa[dg(g)]/ss[dg(g)]; double y=(A[g]-cc*S[g])/sqrt(cc*S[g]);
      double x[8]; x[0]=log(S[g]); x[1]=__builtin_ctzl(g); long q=g; int v=0; while(!pm(q,3)){ q=q/1; long qq=0; long r=q; /* divide by t+1 */ long out=0; int d=dg(r); for(int i=d;i>=1;i--){ if(r>>i&1){ out|=1L<<(i-1); r^=3L<<(i-1);} } q=out; v++; if(!q) break; } x[2]=v;
      x[3]=pm(g,7)==0; x[4]=pm(g,11)==0||pm(g,13)==0; x[5]=__builtin_popcountl(g)&1; x[6]=(g&1); x[7]=pm(g,19)==0||pm(g,25)==0||pm(g,31)==0;
      for(int k=0;k<8;k++){ sx[k]+=x[k]; sxx[k]+=x[k]*x[k]; sxy[k]+=x[k]*y; } sy+=y; syy+=y*y; c++; }
    printf("n %d:",n); const char *nm[8]={"logS","v_t","v_t1","Q2|g","Q3|g","par","g(0)","Q4|g"};
    for(int k=0;k<8;k++){ double cv=sxy[k]/c-sx[k]/c*sy/c; double r=cv/sqrt((sxx[k]/c-sx[k]*sx[k]/c/c)*(syy/c-sy*sy/c/c)); printf(" %s %+.4f",nm[k],r); } printf("\n");
    free(A); free(S); }
  return 0; }
