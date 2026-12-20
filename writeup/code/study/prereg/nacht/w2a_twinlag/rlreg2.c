#include "common.h"
int main(int argc,char**argv){ const char *ad=argv[1]; int n=atoi(argv[2]), T=atoi(argv[3]); const char *rl=argv[4]; int mr=argc>5?atoi(argv[5]):n;
  build_small(n-3); float *S=makeS(n-2); uint32_t *A=loadA(ad,n); float *R=makeR(A,S,n); free(A);
  u64 M=1ull<<(mr-2); FILE *f=fopen(rl,"rb"); float *buf=malloc((T+1)*4);
  int K=T-1; double XtX[16][16]={{0}}, Xty[16]={0}, yy=0, sx[16]={0}, sy=0;
  for(u64 g=0;g<M;g++){ if(fread(buf,4,T+1,f)!=(size_t)(T+1)){fprintf(stderr,"short\n");return 1;} if(!g) continue; double y=R[g]; yy+=y*y; sy+=y;
    for(int i=0;i<K;i++){ double xi=buf[i+2]; sx[i]+=xi; Xty[i]+=xi*y; for(int j=0;j<K;j++) XtX[i][j]+=xi*buf[j+2]; } }
  double N=M-1; for(int i=0;i<K;i++){ Xty[i]=Xty[i]/N-sx[i]*sy/N/N; for(int j=0;j<K;j++) XtX[i][j]=XtX[i][j]/N-sx[i]*sx[j]/N/N; }
  double a[16][17]; for(int i=0;i<K;i++){ for(int j=0;j<K;j++) a[i][j]=XtX[i][j]; a[i][K]=Xty[i]; }
  for(int i=0;i<K;i++){ int p=i; for(int r=i+1;r<K;r++) if(fabs(a[r][i])>fabs(a[p][i])) p=r; for(int c=0;c<=K;c++){ double t=a[i][c]; a[i][c]=a[p][c]; a[p][c]=t; }
    if(fabs(a[i][i])<1e-14) continue; for(int r=0;r<K;r++) if(r!=i){ double fct=a[r][i]/a[i][i]; for(int c=i;c<=K;c++) a[r][c]-=fct*a[i][c]; } }
  printf("n %d varR %.4f | phi(D):",n,yy/N-sy*sy/N/N); for(int i=0;i<K;i++) printf(" D%d:%.3f",i+2,fabs(a[i][i])>1e-14?a[i][K]/a[i][i]:0.0); printf(" | var(comp D):"); for(int i=0;i<K;i++) printf(" %.4f",XtX[i][i]); printf("\n"); return 0; }
