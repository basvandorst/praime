#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
typedef int32_t i32;

static u64 *irrlist[33]; static u64 nirr[33];
static int degree(u64 a){ return a? 63-__builtin_clzll(a) : -1; }
static int divides(u64 g, u64 f){ int dg=degree(g); while(f&&degree(f)>=dg) f^=g<<(degree(f)-dg); return f==0; }
static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d; irrlist[d]=malloc(cap*sizeof(u64)); nirr[d]=0;
    for(u64 low=0; low<cap; low++){ u64 f=(1ull<<d)|low; int ok=1;
      for(int e=1;e<=d/2&&ok;e++) for(u64 i=0;i<nirr[e];i++) if(divides(irrlist[e][i],f)){ok=0;break;}
      if(ok) irrlist[d][nirr[d]++]=f; } }
}
static i32 *F; static u64 N;
static void sieve_into(int n){
  u64 mask=(1ull<<n)-1;
  for(u64 i=0;i<N;i++) F[i]=1;
  for(int d=1; d<=n/2; d++){ int k=n-d;
    for(u64 a=0;a<nirr[d];a++){ u64 gb=irrlist[d][a]; u64 idx=(gb<<k)&mask; u64 cnt=1ull<<k;
      for(u64 s=0;s<cnt;s++){ F[idx]=0; if(s+1<cnt){ int i=__builtin_ctzll(s+1); idx^=(gb<<i)&mask; } } } }
}
static void fwht_i32(void){
  for(u64 len=1; len<N; len<<=1)
    for(u64 i=0;i<N;i+=len<<1)
      for(u64 j=i;j<i+len;j++){ i32 x=F[j], y=F[j+len]; F[j]=x+y; F[j+len]=x-y; }
}
static u64 basis[64];
static void add_basis(u64 v){ for(int i=63;i>=0;i--){ if(!((v>>i)&1)) continue; if(basis[i]) v^=basis[i]; else { basis[i]=v; return; } } }
static int in_span(u64 v){ for(int i=63;i>=0;i--){ if(!((v>>i)&1)) continue; if(!basis[i]) return 0; v^=basis[i]; } return v==0; }
static void nullspace_of(u64 P,int n,u64*out,int*nout){
  int d=degree(P), rows=n-d; u64 mask=(1ull<<n)-1; u64 R[64]; int nr=0;
  for(int j=0;j<rows;j++) R[nr++]=(P<<j)&mask;
  int pivrow[64]; for(int i=0;i<64;i++) pivrow[i]=-1; int used=0;
  for(int c=n-1;c>=0;c--){ int sel=-1;
    for(int r=used;r<nr;r++) if((R[r]>>c)&1){ sel=r; break; }
    if(sel<0) continue;
    u64 t=R[sel]; R[sel]=R[used]; R[used]=t;
    for(int r=0;r<nr;r++) if(r!=used && ((R[r]>>c)&1)) R[r]^=R[used];
    pivrow[c]=used; used++; }
  *nout=0;
  for(int c=0;c<n;c++){ if(pivrow[c]>=0) continue; u64 a=1ull<<c;
    for(int p=0;p<n;p++) if(pivrow[p]>=0 && ((R[pivrow[p]]>>c)&1)) a|=1ull<<p;
    out[(*nout)++]=a; }
}
static u64 clmul(u64 a,u64 b){ u64 r=0; while(b){ int i=__builtin_ctzll(b); r^=a<<i; b&=b-1; } return r; }

int main(int argc,char**argv){
  int n=atoi(argv[1]); int K=argc>2?atoi(argv[2]):9;
  N=1ull<<n;
  build_small(n/2>14?14:n/2);
  F=malloc(N*sizeof(i32));
  sieve_into(n);
  u64 I=0; for(u64 i=0;i<N;i++) I+=F[i];
  fwht_i32();
  u64 tmp[1<<14]; int nt;
  for(int d=1; d<=3; d++) for(u64 i=0;i<nirr[d];i++){ nullspace_of(irrlist[d][i],n,tmp,&nt); for(int j=0;j<nt;j++) add_basis(tmp[j]); }
  u64 v[16]; int nv=K+1;
  for(int j=0;j<nv;j++) v[j]=clmul(0b110,1ull<<j);
  u64 L=1ull<<nv;
  double *G[3];
  for(int c=0;c<3;c++){ G[c]=calloc(L,sizeof(double)); }
  double thr=3.0*sqrt((double)I);
  u64 cnt[3]={0,0,0};
  for(u64 a=1;a<N;a++){
    double u=F[a]; double u2=u*u;
    int cls = in_span(a) ? 0 : (fabs(u)>thr ? 1 : 2);
    u64 lab=0;
    for(int j=0;j<nv;j++) if(__builtin_parityll(a & v[j])) lab|=1ull<<j;
    G[cls][lab]+=u2; cnt[cls]++;
  }
  fprintf(stderr,"classes: A %llu  B %llu  C %llu  (thr %.1f, I %llu)\n",
    (unsigned long long)cnt[0],(unsigned long long)cnt[1],(unsigned long long)cnt[2],thr,(unsigned long long)I);
  for(int c=0;c<3;c++)
    for(u64 len=1; len<L; len<<=1)
      for(u64 i=0;i<L;i+=len<<1)
        for(u64 j=i;j<i+len;j++){ double x=G[c][j], y=G[c][j+len]; G[c][j]=x+y; G[c][j+len]=x-y; }
  printf("# n %d I %llu base %.6f\n",n,(unsigned long long)I,(double)I*I/(double)N);
  for(u64 s=1;s<L;s++){
    u64 h=0; for(int j=0;j<nv;j++) if((s>>j)&1) h^=v[j];
    printf("F %llu %.4f %.4f %.4f\n",(unsigned long long)h,G[0][s]/(double)N,G[1][s]/(double)N,G[2][s]/(double)N);
  }
  return 0;
}
