#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64;
typedef int64_t i64;

static u64 *irr[16]; static u64 nirr[16];

static u64 clmul(u64 a,u64 b){ u64 r=0; while(b){ int i=__builtin_ctzll(b); r^=a<<i; b&=b-1; } return r; }

static void build_irr(int maxd){
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d; unsigned char *c=calloc(cap,1);
    for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
      u64 g=irr[e][i]; int k=d-e; u64 idx=(g<<k)&(cap-1), cnt=1ull<<k;
      for(u64 s=0;s<cnt;s++){ c[idx]=1; if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(g<<j)&(cap-1); } } }
    nirr[d]=0; irr[d]=malloc(cap*8);
    for(u64 l=0;l<cap;l++) if(!c[l]) irr[d][nirr[d]++]=cap|l;
    free(c);
  }
}

static unsigned char *sieve(int n){
  u64 N=1ull<<n, mask=N-1; unsigned char *b=calloc(N,1);
  for(int d=1; 2*d<=n; d++) for(u64 i=0;i<nirr[d];i++){
    u64 G=irr[d][i];
    for(int k=1; k*d<=n; k++){
      if(k>1) G=clmul(G,irr[d][i]);
      int r=n-k*d; u64 idx=(G<<r)&mask, cnt=1ull<<r; unsigned char sq=(k>=2)?0x40:0;
      for(u64 s=0;s<cnt;s++){
        unsigned char v=b[idx]; b[idx]=(unsigned char)((((v&31)+d))|((v&0x60)^0x20)|sq);
        if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(G<<j)&mask; }
      }
      if(2*k*d>n && k*d>n) break;
    }
  }
  return b;
}

static int mu_of(unsigned char v,int n){ if(v&0x40) return 0; int p=((v>>5)&1)^((v&31)<n); return p?-1:1; }
static int la_of(unsigned char v,int n){ int p=((v>>5)&1)^((v&31)<n); return p?-1:1; }

static void fwht(i64 *a,u64 len){
  for(u64 h=1; h<len; h<<=1) for(u64 i=0;i<len;i+=h<<1) for(u64 j=i;j<i+h;j++){ i64 x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; }
}

static void autocorr(unsigned char *b,int n,int which,const char *out){
  u64 N=1ull<<n; i64 *a=malloc(N*8);
  for(u64 i=0;i<N;i++) a[i]= which==1? la_of(b[i],n) : (which==2? (mu_of(b[i],n)!=0) : mu_of(b[i],n));
  fwht(a,N); for(u64 i=0;i<N;i++) a[i]*=a[i]; fwht(a,N);
  FILE *f=fopen(out,"wb"); int32_t *buf=malloc(4096*4);
  for(u64 i=0;i<N;i+=4096){ u64 m=(N-i<4096)?N-i:4096; for(u64 j=0;j<m;j++){ i64 v=a[i+j]; if(v % (i64)N){ fprintf(stderr,"nonint\n"); exit(1);} buf[j]=(int32_t)(v>>n); } fwrite(buf,4,m,f); }
  fclose(f); free(buf); free(a);
}


static void fwhtf(float *a,u64 len){
  for(u64 h=1; h<len; h<<=1) for(u64 i=0;i<len;i+=h<<1) for(u64 j=i;j<i+h;j++){ float x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; }
}
static u64 pmod64(u64 a,u64 b){ int db=63-__builtin_clzll(b); while(a){ int da=63-__builtin_clzll(a); if(da<db) break; a^=b<<(da-db);} return a; }
static int vP(u64 h,u64 P){ if(!h) return 2; int v=0; while(v<2 && pmod64(h,P)==0){ u64 q=0; int db=63-__builtin_clzll(P); while(h){ int da=63-__builtin_clzll(h); if(da<db) break; q|=1ull<<(da-db); h^=P<<(da-db);} h=q; v++; } return v; }
static void autoc_f(unsigned char *b,int n,int which,float *a){
  u64 N=1ull<<n;
  for(u64 i=0;i<N;i++) a[i]= which==1? (float)la_of(b[i],n) : (which==2? (float)(mu_of(b[i],n)!=0) : (float)mu_of(b[i],n));
  fwhtf(a,N); for(u64 i=0;i<N;i++) a[i]*=a[i]; fwhtf(a,N);
  float inv=1.0f/(float)N; for(u64 i=0;i<N;i++) a[i]*=inv;
}
static void zmode(unsigned char *b,int n,const char *cz,const char *lz){
  u64 N=1ull<<n; float *c=malloc(N*4), *s=malloc(N*4);
  autoc_f(b,n,0,c); autoc_f(b,n,2,s);
  fprintf(stderr,"check C0=%.1f S0=%.1f exp %llu\n",c[0],s[0],(unsigned long long)(N/2));
  double sc2=0,ss=0,m2=0,m4=0,zmax=0; long long t4=0, nonint=0; i64 Vk[40]; memset(Vk,0,sizeof Vk); double cl[2][3][2]; memset(cl,0,sizeof cl); u64 P[2]={2,7};
  FILE *f=fopen(cz,"wb"); int16_t *buf=malloc(65536*2); u64 bi=0;
  for(u64 h=0;h<N;h++){
    float zc=0;
    { double cr=rintf(c[h]); if(fabs(c[h]-cr)>0.25 || ((long long)cr)%2!=0) nonint++; int dg=h?63-__builtin_clzll(h):-1; Vk[dg+1]+=(i64)cr; }
    if(h){ double C=rintf(c[h]), S=rintf(s[h]); sc2+=C*C; ss+=2*S; double z=C/sqrt(2*S); zc=(float)z; if(fabs(z)>zmax) zmax=fabs(z); if(fabs(z)>4) t4++; m2+=z*z; m4+=z*z*z*z;
      for(int p=0;p<2;p++){ int v=vP(h,P[p]); cl[p][v][0]+=C*C; cl[p][v][1]+=2*S; } }
    double q=rint(zc*4096.0); if(q>32767) q=32767; if(q<-32767) q=-32767; buf[bi++]=(int16_t)q;
    if(bi==65536||h==N-1){ fwrite(buf,2,bi,f); bi=0; }
  }
  fclose(f);
  double K=(double)(N-1); m2/=K; m4/=K;
  printf("n=%d V1 R=%.6f kurt=%.5f\n",n,sc2/ss,m4/(m2*m2));
  printf("n=%d M1 zmax=%.4f T1 count4=%lld exp4=%.3f nonint=%lld\n",n,zmax,t4,K*erfc(4/sqrt(2.0)),nonint);
  { i64 cum=0; printf("n=%d VK",n); for(int k=0;k<=n;k++){ cum+=Vk[k]; printf(" %lld",(long long)cum);} printf("\n"); }
  for(int p=0;p<2;p++) printf("n=%d V3 P=%llu v0=%.5f v1=%.5f v2=%.5f\n",n,(unsigned long long)P[p],cl[p][0][0]/cl[p][0][1],cl[p][1][0]/cl[p][1][1],cl[p][2][0]/cl[p][2][1]);
  free(s);
  if(lz){ autoc_f(b,n,1,c); double sl=0; f=fopen(lz,"wb"); bi=0; double sd=sqrt((double)(2*N));
    for(u64 h=0;h<N;h++){ double L=h?rintf(c[h]):0; if(h) sl+=L*L; double q=rint(L/sd*4096.0); if(q>32767) q=32767; if(q<-32767) q=-32767; buf[bi++]=(int16_t)q; if(bi==65536||h==N-1){ fwrite(buf,2,bi,f); bi=0; } }
    fclose(f); printf("n=%d LV=%.6f\n",n,sl/(K*2.0*N)); }
  free(c); free(buf);
}

static void pairmode(int n,const char *hl){
  u64 N=1ull<<n, N2=N<<1;
  unsigned char *b=sieve(n); signed char *m1=(signed char*)b; for(u64 i=0;i<N;i++) m1[i]=(signed char)mu_of(b[i],n);
  unsigned char *b2=sieve(n+1); signed char *m2=(signed char*)b2; for(u64 i=0;i<N2;i++) m2[i]=(signed char)mu_of(b2[i],n+1);
  i64 s1=0,s2=0; for(u64 i=0;i<N;i++) s1+=m1[i]; for(u64 i=0;i<N2;i++) s2+=m2[i];
  fprintf(stderr,"pair sums %lld %lld\n",(long long)s1,(long long)s2);
  FILE *f=fopen(hl,"r"); unsigned long long h;
  while(fscanf(f,"%llu",&h)==1){
    i64 c[3]={0},q[3]={0}; u64 hs[3]={h,h,h<<1}; signed char *arr[3]={m1,m2,m2}; u64 lens[3]={N,N2,N2};
    for(int k=0;k<3;k++){ signed char *a=arr[k]; u64 hh=hs[k]; i64 cc=0,qq=0; for(u64 x=0;x<lens[k];x++){ int p=a[x]*a[x^hh]; cc+=p; qq+=p*p; } c[k]=cc; q[k]=qq; }
    printf("%llu %lld %lld %lld %lld %lld %lld\n",h,(long long)c[0],(long long)q[0],(long long)c[1],(long long)q[1],(long long)c[2],(long long)q[2]); fflush(stdout);
  }
}

int main(int argc,char**argv){
  int n=atoi(argv[1]); const char *mode=argv[2];
  build_irr(14);
  if(!strcmp(mode,"pair")){ pairmode(n,argv[3]); return 0; }
  unsigned char *b=sieve(n); u64 N=1ull<<n;
  i64 smu=0, sla=0, nir=0, nsf=0;
  for(u64 i=0;i<N;i++){ int m=mu_of(b[i],n); smu+=m; sla+=la_of(b[i],n); if(m) nsf++; if((b[i]&31)==0) nir++; }
  i64 exla = (n%2==0)? (1ll<<(n/2)) : -(1ll<<((n+1)/2));
  i64 exmu = n==0?1:(n==1?-2:0);
  fprintf(stderr,"n=%d summu=%lld (exp %lld) sumla=%lld (exp %lld) irr=%lld sqfree=%lld\n",n,(long long)smu,(long long)exmu,(long long)sla,(long long)exla,(long long)nir,(long long)nsf);
  if(smu!=exmu || sla!=exla) { fprintf(stderr,"VALIDATION FAIL\n"); return 1; }
  if(!strcmp(mode,"mu")){ FILE *f=fopen(argv[3],"wb"); for(u64 i=0;i<N;i++){ signed char c=(signed char)mu_of(b[i],n); fwrite(&c,1,1,f);} fclose(f); }
  else if(!strcmp(mode,"fwht")){ autocorr(b,n,0,argv[3]); if(argc>4) autocorr(b,n,1,argv[4]); if(argc>5) autocorr(b,n,2,argv[5]); }
  else if(!strcmp(mode,"bits")){ FILE *f=fopen(argv[3],"wb"); for(u64 i=0;i<N;i++){ int m=mu_of(b[i],n), l=la_of(b[i],n); unsigned char c=(unsigned char)((m!=0)|((m<0)<<1)|((l<0)<<2)|(((b[i]&31)==0)<<3)); fwrite(&c,1,1,f);} fclose(f); }
  else if(!strcmp(mode,"classsum")){ for(int m=1;m<=n;m++){ u64 G=1ull<<m; i64 *cs=calloc(G,8); for(u64 i=0;i<N;i++) cs[i>>(n-m)]+=mu_of(b[i],n); i64 V=0; for(u64 c=0;c<G;c++) V+=cs[c]*cs[c]; printf("n=%d CLASSSUM m=%d V=%lld\n",n,m,(long long)V); free(cs);} }
  else if(!strcmp(mode,"z")){ zmode(b,n,argv[3],argc>4?argv[4]:NULL); }
  else if(!strcmp(mode,"sample")){
    FILE *f=fopen(argv[3],"r"); unsigned long long h;
    signed char *mu=malloc(N); for(u64 i=0;i<N;i++) mu[i]=(signed char)mu_of(b[i],n);
    free(b); b=NULL;
    while(fscanf(f,"%llu",&h)==1){ i64 s=0; for(u64 i=0;i<N;i++) s+=mu[i]*mu[i^h]; printf("%llu %lld\n",h,(long long)s); fflush(stdout); }
  }
  return 0;
}
