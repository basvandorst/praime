/* Exact per-direction facet count for the integer hull of the CLOSED ball x^2+y^2+z^2 <= N, N integer.
   Adapted from h50/facets.c (which used the open ball of real radius r).
   For every primitive v in Z^3 with |v|^2 <= V2max (enumerated over 0<=a<=b<=c with orbit weights of the
   48-element symmetry group of the ball, which preserves Z^3 and the ball): L_v = Z^3 cap v^perp (Gauss-reduced),
   w with <w,v> = 1 (plane m is m*w + L_v), planes m = m0, m0-1, ... with m0 = floor(sqrt(N |v|^2));
   facet with outer normal v iff the first plane holding a lattice point of the closed ball holds 3 non-collinear ones.
   Membership test is exact integer arithmetic x^2+y^2+z^2 <= N.
   usage: facets_int N V2max      -> prints RES line with f2. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef long long ll;
static ll gcd3(ll a, ll b){ a=llabs(a); b=llabs(b); while(b){ ll t=a%b; a=b; b=t;} return a; }
static ll egcd(ll a, ll b, ll *x, ll *y){ if(b==0){ *x=(a>=0)?1:-1; *y=0; return llabs(a);} ll x1,y1; ll g=egcd(b, ((a%b)+b)%b, &x1,&y1); ll q=(a - (((a%b)+b)%b))/b; *x=y1; *y=x1-q*y1; return g; }
static void basis(ll a, ll b, ll c, ll k1[3], ll k2[3], ll w[3]){
  ll u,x; ll g=egcd(a,b,&u,&x);
  if(g==0){ k1[0]=1;k1[1]=0;k1[2]=0; k2[0]=0;k2[1]=1;k2[2]=0; w[0]=0;w[1]=0;w[2]=c; return; }
  k1[0]=b/g; k1[1]=-a/g; k1[2]=0;
  k2[0]=u*c; k2[1]=x*c; k2[2]=-g;
  ll s,t; ll g2=egcd(g,c,&s,&t);
  if(g2!=1){ fprintf(stderr,"not primitive\n"); exit(1); }
  w[0]=s*u; w[1]=s*x; w[2]=t;
}
static ll dot(const ll*p,const ll*q){ return p[0]*q[0]+p[1]*q[1]+p[2]*q[2]; }
static void reduce(ll k1[3], ll k2[3]){
  for(;;){
    ll n1=dot(k1,k1), n2=dot(k2,k2);
    if(n1>n2){ ll t[3]; memcpy(t,k1,sizeof t); memcpy(k1,k2,sizeof t); memcpy(k2,t,sizeof t); ll s=n1;n1=n2;n2=s; }
    ll d=dot(k1,k2);
    if(2*llabs(d)<=n1) return;
    ll q = (ll)llround((double)d/(double)n1);
    if(q==0) return;
    for(int i=0;i<3;i++) k2[i]-=q*k1[i];
  }
}
static ll isqrt_ll(ll n){ ll r=(ll)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }

/* facet test for the closed ball of squared radius N (integer) */
static int facet_dir(ll N, ll m0, const ll v[3], ll v2, const ll k1[3], const ll k2[3], const ll w[3], int *jfirst, int *npts){
  ll G11=dot(k1,k1), G12=dot(k1,k2), G22=dot(k2,k2);
  double det = (double)G11*(double)G22-(double)G12*(double)G12;
  double nk1=sqrt((double)G11), nk2=sqrt((double)G22), nv=sqrt((double)v2);
  for(int j=0; j<100000; j++){
    ll m = m0 - j;
    double rho2 = ((double)N*(double)v2 - (double)m*(double)m)/(double)v2; /* >= 0 for j = 0 by choice of m0 */
    if(rho2<0) rho2=0;
    double rho=sqrt(rho2);
    ll x0[3]={m*w[0],m*w[1],m*w[2]};
    double d[3]; for(int i=0;i<3;i++) d[i]=(double)m*(double)v[i]/(double)v2-(double)x0[i];
    double b1=d[0]*k1[0]+d[1]*k1[1]+d[2]*k1[2], b2=d[0]*k2[0]+d[1]*k2[1]+d[2]*k2[2];
    double s=( (double)G22*b1-(double)G12*b2)/det, t=((double)G11*b2-(double)G12*b1)/det;
    double hi=rho*nk2/nv+1e-6, hj=rho*nk1/nv+1e-6;
    ll i0=(ll)floor(s-hi)-1, i1=(ll)ceil(s+hi)+1, j0=(ll)floor(t-hj)-1, j1=(ll)ceil(t+hj)+1;
    int cnt=0; ll P1[2]={0,0},P2[2]={0,0}; int have2=0, nonc=0;
    for(ll i=i0;i<=i1;i++) for(ll jj=j0;jj<=j1;jj++){
      ll x=x0[0]+i*k1[0]+jj*k2[0], y=x0[1]+i*k1[1]+jj*k2[1], z=x0[2]+i*k1[2]+jj*k2[2];
      if(x*x+y*y+z*z<=N){
        if(cnt==0){P1[0]=i;P1[1]=jj;}
        else if(!have2){P2[0]=i;P2[1]=jj;have2=1;}
        else if(!nonc){ ll cr=(P2[0]-P1[0])*(jj-P1[1])-(P2[1]-P1[1])*(i-P1[0]); if(cr!=0) nonc=1; }
        cnt++;
      }
    }
    if(cnt>0){ *jfirst=j; *npts=cnt; return nonc; }
  }
  *jfirst=-1; *npts=0; return 0;
}

int main(int argc,char**argv){
  if(argc<3){ fprintf(stderr,"usage: facets_int N V2max\n"); return 1; }
  ll N=atoll(argv[1]); ll V2max=atoll(argv[2]);
  ll V=isqrt_ll(V2max);
  ll nprim=0, nf=0, maxv2=0; double sumj=0;
  for(ll a=0;a<=V;a++) for(ll b=a;b<=V;b++) for(ll c=b;c<=V;c++){
    ll v2=a*a+b*b+c*c; if(v2==0||v2>V2max) continue;
    if(gcd3(gcd3(a,b),c)!=1) continue;
    /* orbit weight under signed permutations */
    int nz=(a!=0)+(b!=0)+(c!=0);
    int nperm; if(a==b&&b==c) nperm=1; else if(a==b||b==c) nperm=3; else nperm=6;
    ll wgt=(ll)nperm<<nz;
    nprim+=wgt;
    ll v[3]={a,b,c}, k1[3],k2[3],w[3]; basis(a,b,c,k1,k2,w); reduce(k1,k2);
    ll m0=isqrt_ll(N*v2);
    int jf,np; int f=facet_dir(N,m0,v,v2,k1,k2,w,&jf,&np);
    if(f){ nf+=wgt; if(v2>maxv2) maxv2=v2; sumj+=wgt*jf; }
  }
  double r=sqrt((double)N); double omega=4*M_PI*pow(r,1.5);
  printf("RES N=%lld r=%.6f V2max=%lld nprim=%lld f2=%lld f2/Omega=%.5f max_facet_v2=%lld mean_jfirst=%.3f\n",N,r,V2max,nprim,nf,nf/omega,maxv2,nf?sumj/nf:0.0);
  return 0;
}
