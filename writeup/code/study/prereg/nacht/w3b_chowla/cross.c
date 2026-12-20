#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
static u64 clmul(u64 a,u64 b){ u64 r=0; while(b){ int i=__builtin_ctzll(b); r^=a<<i; b&=b-1; } return r; }
static u64 pmod64(u64 a,u64 b){ int db=63-__builtin_clzll(b); while(a){ int da=63-__builtin_clzll(a); if(da<db) break; a^=b<<(da-db);} return a; }
static int vP(u64 h,u64 P){ if(!h) return 2; int v=0; while(v<2 && pmod64(h,P)==0){ u64 q=0; int db=63-__builtin_clzll(P); while(h){ int da=63-__builtin_clzll(h); if(da<db) break; q|=1ull<<(da-db); h^=P<<(da-db);} h=q; v++; } return v; }
static int16_t *load(const char *p,u64 N){ int16_t *a=malloc(N*2); FILE *f=fopen(p,"rb"); if(!f||fread(a,2,N,f)!=N){ fprintf(stderr,"load %s\n",p); exit(1);} fclose(f); return a; }
static double rho_local(int d,int v){ double q=pow(2,d); if(v==0) return (1-2/q)/((1-2/(q*q))*sqrt(q)); if(v==1) return (1-1/q)/sqrt((1-2/(q*q))*(1-1/(q*q))*q); return 1/((1+1/q)*sqrt(q)); }
int main(int argc,char**argv){
  int n=atoi(argv[1]), m=atoi(argv[2]); u64 Q=strtoull(argv[3],0,0); const char *kind=argv[4];
  u64 N=1ull<<n, Nm=1ull<<m; char pa[256],pb[256]; sprintf(pa,"zt/%sz_%d.bin",kind,n); sprintf(pb,"zt/%sz_%d.bin",kind,m);
  int16_t *a=load(pa,N), *b=load(pb,Nm);
  u64 F[2]; int nf=0; if(Q==6){F[0]=2;F[1]=3;nf=2;} else {F[0]=Q;nf=1;}
  double sxy[3]={0},sx[3]={0},sy[3]={0},pr[3]={0}; u64 k[3]={0};
  for(u64 h=1;h<N;h++){
    u64 g=clmul(h,Q); if(g>=Nm){ fprintf(stderr,"deg\n"); exit(1);}
    int cls= (nf==1)? vP(h,Q) : 0;
    double p=1; for(int i=0;i<nf;i++){ int d=63-__builtin_clzll(F[i]); p*=rho_local(d,vP(h,F[i])); }
    double x=a[h]/4096.0, y=b[g]/4096.0;
    sxy[cls]+=x*y; sx[cls]+=x*x; sy[cls]+=y*y; pr[cls]+=p; k[cls]++;
  }
  for(int c=0;c<3;c++) if(k[c]) printf("X %s n=%d m=%d Q=%llu class=%d rho=%.5f pred=%.5f K=%llu\n",kind,n,m,(unsigned long long)Q,c,sxy[c]/sqrt(sx[c]*sy[c]),pr[c]/k[c],(unsigned long long)k[c]);
  return 0;
}
