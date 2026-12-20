#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef int64_t i64;
static int q=3;
static i64 pw[32];
static int *irr[32]; static i64 nirr[32];
static unsigned char* sieve_deg(int n){
  i64 size=pw[n]; unsigned char*mark=calloc(size,1);
  int prod[40], m[40], g[40];
  for(int d=1; d<=n/2; d++){ int k=n-d;
    for(i64 a=0;a<nirr[d];a++){
      memcpy(g,irr[d]+a*d,sizeof(int)*d); g[d]=1;
      memset(prod,0,sizeof prod); memset(m,0,sizeof m);
      i64 idx=0;
      for(int j=0;j<=d;j++){ prod[j+k]=g[j]; if(j+k<n) idx+=g[j]*pw[j+k]; }
      i64 cnt=pw[k];
      for(i64 s=0;s<cnt;s++){ mark[idx]=1; int i=0;
        while(i<k){ for(int j=0;j<=d;j++){ int pos=i+j; int o=prod[pos]; int nv=o+g[j]; if(nv>=q) nv-=q; prod[pos]=nv; if(pos<n) idx+=(i64)(nv-o)*pw[pos]; }
          if(++m[i]==q){ m[i]=0; i++; } else break; } }
    } }
  return mark;
}
static void build_lists(int maxd){
  for(int d=1; d<=maxd; d++){
    unsigned char*mk=sieve_deg(d);
    irr[d]=malloc(pw[d]*d*sizeof(int)); nirr[d]=0;
    for(i64 i=0;i<pw[d];i++) if(!mk[i]){ i64 v=i; for(int j=0;j<d;j++){ irr[d][nirr[d]*d+j]=v%q; v/=q; } nirr[d]++; }
    free(mk);
  }
}
static i64 mobi(int n){ int r=1,m=n; for(int p=2;(long)p*p<=m;p++){ if(m%p==0){ m/=p; if(m%p==0) return 0; r=-r; } } if(m>1) r=-r; return r; }
int main(int argc,char**argv){
  int n=atoi(argv[1]); q=atoi(argv[2]);
  pw[0]=1; for(int i=1;i<32;i++) pw[i]=pw[i-1]*q;
  build_lists(n-1>10?10:n-1);
  i64 size=pw[n];
  double *R=malloc(size*sizeof(double));
  for(i64 i=0;i<size;i++) R[i]=1.0;
  int gd[40], prod[40], mm[40];
  for(int d=1; d<=n-1 && d<=10; d++){
    double fac=((double)pw[d]-1.0)/((double)pw[d]-2.0);
    int k=n-d;
    for(i64 a=0;a<nirr[d];a++){
      memcpy(gd,irr[d]+a*d,sizeof(int)*d); gd[d]=1;
      memset(prod,0,sizeof prod); memset(mm,0,sizeof mm);
      i64 idx=0;
      for(int j=0;j<=d;j++){ prod[j+0]=gd[j]; if(j<n) idx+=gd[j]*pw[j]; }
      i64 cnt=pw[k];
      for(i64 s=0;s<cnt;s++){
        if(idx<size) R[idx]*=fac;
        int i=0;
        while(i<k){ for(int j=0;j<=d;j++){ int pos=i+j; int o=prod[pos]; int nv=o+gd[j]; if(nv>=q) nv-=q; prod[pos]=nv; if(pos<n) idx+=(i64)(nv-o)*pw[pos]; }
          if(++mm[i]==q){ mm[i]=0; i++; } else break; }
      }
    }
  }
  long double S0=0;
  for(int d=1; d<=40; d++){ long double Q=powl((long double)q,d); if(Q<2.5) { }
    long double cnt=0; { long long s=0; for(int e=1;e<=d;e++) if(d%e==0) s+=mobi(e)*(long long)powl((long double)q,d/e); cnt=(long double)s/d; }
    S0+=cnt*(log1pl(-2/Q)-2*log1pl(-1/Q)); }
  S0=expl(S0);
  long double tot=0; for(i64 i=1;i<size;i++) tot+=R[i];
  long double SS=S0*tot;
  long long I=0; { long long s=0; for(int e=1;e<=n;e++) if(n%e==0) s+=mobi(e)*(long long)powl((long double)q,n/e); I=s/n; }
  long double base=(long double)I*I/(long double)size;
  long double err=(long double)I*(I-1)-base*SS;
  printf("q %d n %2d  I %lld  sum S = %.4Lf (3^n = %lld)  deficit 3^n - sumS = %.4Lf  total error/base = %.5Lf\n",
    q,n,I,SS,(long long)size,(long double)size-SS,err/base);
  return 0;
}
