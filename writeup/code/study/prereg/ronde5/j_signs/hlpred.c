#include "f2common.h"
static int n; static u64 N;
static u32 *off; static u32 *plist; static double *pq; static double (*rat4)[4]; static double (*rat3)[3];
static unsigned char *r7; static double *S;
static int nu_of_mask[64];
static double L7_4[5]={0, 192.0/81, 128.0/81, 64.0/81, 0};
static double L7_3[4]={0, 0.75*64/27, 0.5*64/27, 0.25*64/27};
static double C3P;
static int adm(u64 x){ return x && !(x&1) && !(__builtin_popcountll(x)&1); }
static int comps(int mask){ int par[4]={0,1,2,3}; int e[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
  for(int i=0;i<6;i++) if(mask>>i&1){ int a=e[i][0],b=e[i][1]; while(par[a]!=a) a=par[a]; while(par[b]!=b) b=par[b]; if(a!=b) par[a]=b; }
  int c=0; for(int i=0;i<4;i++) if(par[i]==i) c++; return c; }
static int distinct(int a,int b,int c,int d){ int s=(1<<a)|(1<<b)|(1<<c)|(1<<d); return __builtin_popcount(s); }
static double S3of(u64 a,u64 b){
  if(!adm(a)||!adm(b)||a==b) return 0;
  int s=(1<<0)|(1<<r7[a])|(1<<r7[b]); double v=16.0*L7_3[__builtin_popcount(s)]*C3P;
  u32 ia=off[a],ea=off[a+1],ib=off[b],eb=off[b+1]; u64 c=a^b; u32 ic=off[c],ec=off[c+1];
  u32 tmpP[64]; int tm[64]; int nt=0;
  for(u32 i=ia;i<ea;i++){ tmpP[nt]=plist[i]; tm[nt++]=1; }
  for(u32 i=ib;i<eb;i++){ int f=-1; for(int t=0;t<nt;t++) if(tmpP[t]==plist[i]){f=t;break;} if(f<0){ tmpP[nt]=plist[i]; tm[nt++]=2; } else tm[f]|=2; }
  for(u32 i=ic;i<ec;i++){ int f=-1; for(int t=0;t<nt;t++) if(tmpP[t]==plist[i]){f=t;break;} if(f<0){ tmpP[nt]=plist[i]; tm[nt++]=4; } else tm[f]|=4; }
  for(int t=0;t<nt;t++){ int nu=(tm[t]==7)?1:2; v*=rat3[tmpP[t]][nu]; }
  return v; }
static double S4of(u64 h,u64 hp,u64 j){
  if(!adm(h)||!adm(hp)||!adm(j)) return 0;
  u32 sP[96]; int sm[96]; int ns=0;
  for(u32 i=off[h];i<off[h+1];i++){ sP[ns]=plist[i]; sm[ns++]=1; }
  for(u32 i=off[hp];i<off[hp+1];i++){ int f=-1; for(int t=0;t<ns;t++) if(sP[t]==plist[i]){f=t;break;} if(f<0){ sP[ns]=plist[i]; sm[ns++]=32; } else sm[f]|=32; }
  u64 v2=j^hp, v3=j^h, v4=j^h^hp;
  int nu7=distinct(0,r7[h],r7[j],r7[v2]); if(nu7==4) return 0;
  u64 vv[4]={j,v2,v3,v4}; int bb[4]={2,4,8,16};
  for(int w=0;w<4;w++){ u64 x=vv[w]; for(u32 i=off[x];i<off[x+1];i++){ u32 p=plist[i]; int f=-1; for(int t=0;t<ns;t++) if(sP[t]==p){f=t;break;} if(f<0){ sP[ns]=p; sm[ns++]=bb[w]; } else sm[f]|=bb[w]; } }
  double v=64.0*L7_4[nu7]*C3C;
  for(int t=0;t<ns;t++){ int nu=nu_of_mask[sm[t]]; if(nu<4) v*=rat4[sP[t]][nu]; }
  return v; }
int main(int argc,char**argv){
  n=atoi(argv[1]); N=1ull<<n; int full=atoi(argv[2]);
  build_small(n-1);
  u32 np=0; for(int d=3; d<n; d++) np+=nirr[d];
  pq=malloc(sizeof(double)*(np+1)); rat4=malloc(sizeof(double)*4*(full?np+1:1)); rat3=malloc(sizeof(double)*3*(np+1));
  off=calloc(N+1,sizeof(u32));
  {
    long double lc=0; for(int d=3; d<=120; d++){ long double q=powl(2.0L,d); long double I=0;
      for(int e=1;e<=d;e++) if(d%e==0){ int m=d/e,mu=1,x=m; for(int p=2;p<=x;p++){ if(x%p==0){ x/=p; if(x%p==0){mu=0;break;} mu=-mu; } } I+=mu*powl(2.0L,e); }
      I/=d; lc+=I*(log1pl(-3/q)-3*log1pl(-1/q)); }
    C3P=(double)expl(lc);
  }
  u32 idx=0;
  for(int d=3; d<n; d++) for(u64 i=0;i<nirr[d];i++){ u64 P=irrlist[d][i]; double q=(double)(1ull<<d); pq[idx]=q;
    if(full) for(int v=1;v<=3;v++) rat4[idx][v]=(1-v/q)/(1-4/q);
    for(int v=1;v<=2;v++) rat3[idx][v]=(1-v/q)/(1-3/q);
    for(u64 m=1; m<(1ull<<(n-d)); m++) off[clmul(P,m)+1]++;
    idx++; }
  for(u64 x=0;x<N;x++) off[x+1]+=off[x];
  plist=malloc(sizeof(u32)*(off[N]+1));
  u32 *fill=malloc(sizeof(u32)*N); memcpy(fill,off,sizeof(u32)*N);
  idx=0;
  for(int d=3; d<n; d++) for(u64 i=0;i<nirr[d];i++){ u64 P=irrlist[d][i];
    for(u64 m=1; m<(1ull<<(n-d)); m++){ u64 x=clmul(P,m); plist[fill[x]++]=idx; } idx++; }
  free(fill);
  r7=malloc(N); for(u64 x=0;x<N;x++) r7[x]=(unsigned char)pmod(x,7);
  S=malloc(sizeof(double)*N);
  for(u64 x=0;x<N;x++){ if(!adm(x)){ S[x]=0; continue; } double v=S0C; if(r7[x]==0) v*=1.5;
    for(u32 i=off[x];i<off[x+1];i++){ double q=pq[plist[i]]; v*=(q-1)/(q-2); } S[x]=v; }
  for(int m=0;m<64;m++) nu_of_mask[m]=comps(m);
  long double Ibig=0; for(int e=1;e<=n;e++) if(n%e==0){ int m=n/e,mu=1,x=m; for(int p=2;p<=x;p++){ if(x%p==0){ x/=p; if(x%p==0){mu=0;break;} mu=-mu; } } Ibig+=mu*powl(2.0L,e); }
  long double I=Ibig/n;
  u64 *admv=malloc(sizeof(u64)*(N>>2)); u64 na=0; for(u64 x=1;x<N;x++) if(adm(x)) admv[na++]=x;
  if(full==2){ for(int a=3;a+2<argc;a+=3){ u64 h=strtoull(argv[a],0,10),hp=strtoull(argv[a+1],0,10),j=strtoull(argv[a+2],0,10); printf("%llu %llu %llu %.12e %.12e\n",(unsigned long long)h,(unsigned long long)hp,(unsigned long long)j,S4of(h,hp,j),S3of(h,hp)); } return 0; }
  { long double sS=0; for(u64 x=1;x<N;x++) sS+=S[x]; printf("n %d ALL sumS %.12Le nadm %llu\n",n,sS,(unsigned long long)na); }
  for(int a=3;a<argc;a++){
    char typ; u64 K=0,Qf=0; char *s=argv[a]; typ=s[0];
    if(typ=='a'||typ=='m') K=strtoull(s+2,0,10);
    else { char *p=s+2; K=strtoull(p,&p,10); Qf=strtoull(p+1,0,10); }
    long double Q=0,Y=0,D3=0,Y2=0,SS1=0,SS2=0; u64 nh=0;
    for(u64 ih=0; ih<na; ih++){ u64 h=admv[ih], hp;
      if(typ=='m'){ hp=clmul(h,K); if(hp>=N) continue; }
      else { hp=h^K; if(hp==0) continue; }
      if(typ=='r' && pmod(h,Qf)!=0) continue;
      if(typ=='s' && pmod(h,Qf)==0) continue;
      nh++; SS1+=S[h]; SS2+=S[hp]; Y+=(long double)S[h]*S[hp]; Y2+=(long double)S[h]*S[h];
      D3+=S3of(h,hp)+S3of(h,h^hp);
      if(!full) continue;
      u32 sP[64]; int sm[64]; int ns=0;
      for(u32 i=off[h];i<off[h+1];i++){ sP[ns]=plist[i]; sm[ns++]=1; }
      for(u32 i=off[hp];i<off[hp+1];i++){ int f=-1; for(int t=0;t<ns;t++) if(sP[t]==plist[i]){f=t;break;} if(f<0){ sP[ns]=plist[i]; sm[ns++]=32; } else sm[f]|=32; }
      int rh=r7[h], rhp=r7[hp];
      long double qh=0;
      for(u64 ij=0; ij<na; ij++){ u64 j=admv[ij];
        if(j==h||j==hp||j==(h^hp)) continue;
        u64 v2=j^hp, v3=j^h, v4=j^h^hp;
        int nu7=distinct(0,rh,r7[j],r7[v2]); if(nu7==4) continue;
        u32 tP[96]; int tm[96]; int nt=ns; memcpy(tP,sP,sizeof(u32)*ns); memcpy(tm,sm,sizeof(int)*ns);
        u64 vv[4]={j,v2,v3,v4}; int bb[4]={2,4,8,16};
        for(int w=0;w<4;w++){ u64 x=vv[w]; for(u32 i=off[x];i<off[x+1];i++){ u32 p=plist[i]; int f=-1; for(int t=0;t<nt;t++) if(tP[t]==p){f=t;break;} if(f<0){ tP[nt]=p; tm[nt++]=bb[w]; } else tm[f]|=bb[w]; } }
        double v=64.0*L7_4[nu7]*C3C;
        for(int t=0;t<nt;t++){ int nu=nu_of_mask[tm[t]]; if(nu<4) v*=rat4[tP[t]][nu]; }
        qh+=v; }
      Q+=qh;
      (void)rhp;
    }
    long double Nn=(long double)N, base=I*I/Nn;
    long double Dbar=(Q-Nn*Y)/Nn;
    long double CP1=base*base*Dbar+2.0L*I*I*I/(Nn*Nn)*D3;
    printf("n %d %s nh %llu I %.0Lf Y %.10Le Y2 %.10Le D3 %.10Le SS1 %.10Le SS2 %.10Le",n,s,(unsigned long long)nh,I,Y,Y2,D3,SS1,SS2);
    if(full) printf(" Q %.12Le Dbar %.8Lf rhoP1 %.8Lf rhoP1n2 %.5Lf",Q,Dbar,CP1/(base*nh),CP1/(base*nh)*n*n);
    printf("\n"); fflush(stdout);
  }
  return 0;
}
