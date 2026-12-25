/* Exact per-direction facet model for the integer hull of a ball of radius r in R^3.
   For every primitive v in Z^3 with |v|^2 <= V2max: lattice L_v = Z^3 cap v^perp (Gauss-reduced
   integer basis), w with <w,v> = 1 (plane m is m*w + L_v), planes m = m0, m0-1, ... ;
   facet with outer normal v iff the first plane holding a lattice point inside the ball holds 3
   non-collinear ones.
   modes:
     exact  r V2max            : exact count, m0 = floor(r|v|), ball radius r.  f_2 exactly.
     phi    r V2max seed       : m0 exact, depth phase phi uniform random per v (model check).
     shell  mu T0 T1 seed N    : primitive v with T0^2 <= |v|^2 < T1^2, r = mu*|v|^2, m0 uniform
                                 random mod |v|^2, phi uniform; prints the facet fraction (N passes).
   Output: lines "RES ..." plus a histogram of facets by |v|^2 (exact/phi modes).            */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

typedef long long ll;
static ll gcd3(ll a, ll b){ a=llabs(a); b=llabs(b); while(b){ ll t=a%b; a=b; b=t;} return a; }
static ll egcd(ll a, ll b, ll *x, ll *y){ if(b==0){ *x=(a>=0)?1:-1; *y=0; return llabs(a);} ll x1,y1; ll g=egcd(b, ((a%b)+b)%b, &x1,&y1); /* a = q b + rr, rr>=0 */ ll q=(a - (((a%b)+b)%b))/b; *x=y1; *y=x1-q*y1; return g; }

static uint64_t rs=88172645463325252ULL;
static double urand(void){ rs^=rs<<7; rs^=rs>>9; return (rs>>11)*(1.0/9007199254740992.0); }

/* basis of L_v and w; v=(a,b,c) primitive */
static void basis(ll a, ll b, ll c, ll k1[3], ll k2[3], ll w[3]){
  ll u,x; ll g=egcd(a,b,&u,&x); /* u a + x b = g */
  if(g==0){ k1[0]=1;k1[1]=0;k1[2]=0; k2[0]=0;k2[1]=1;k2[2]=0; w[0]=0;w[1]=0;w[2]=c; return; } /* c=+-1 */
  k1[0]=b/g; k1[1]=-a/g; k1[2]=0;
  k2[0]=u*c; k2[1]=x*c; k2[2]=-g;
  ll s,t; ll g2=egcd(g,c,&s,&t); /* s g + t c = 1 */
  if(g2!=1){ fprintf(stderr,"not primitive\n"); exit(1); }
  w[0]=s*u; w[1]=s*x; w[2]=t;
}
static ll dot(const ll*p,const ll*q){ return p[0]*q[0]+p[1]*q[1]+p[2]*q[2]; }

/* Gauss (Lagrange) reduction of (k1,k2) */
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

/* returns 1 if facet, 0 if not. r2 = r^2 (double), m0 first plane index, v, bases. also *jfirst */
static int facet_dir(double r2, ll m0, const ll v[3], ll v2, const ll k1[3], const ll k2[3], const ll w[3], int *jfirst, int *npts){
  ll G11=dot(k1,k1), G12=dot(k1,k2), G22=dot(k2,k2);
  double det = (double)G11*(double)G22-(double)G12*(double)G12; /* = v2^2 */
  double nk1=sqrt((double)G11), nk2=sqrt((double)G22), nv=sqrt((double)v2);
  for(int j=0; j<100000; j++){
    ll m = m0 - j;
    double rho2 = (r2*(double)v2 - (double)m*(double)m)/(double)v2; /* disc radius^2 in plane m */
    if(rho2<=0){ *jfirst=j; *npts=0; return 0; }
    double rho=sqrt(rho2);
    ll x0[3]={m*w[0],m*w[1],m*w[2]};
    /* centre p = (m/v2) v ; d = p - x0 ; coordinates (s,t): Gram system */
    double d[3]; for(int i=0;i<3;i++) d[i]=(double)m*(double)v[i]/(double)v2-(double)x0[i];
    double b1=d[0]*k1[0]+d[1]*k1[1]+d[2]*k1[2], b2=d[0]*k2[0]+d[1]*k2[1]+d[2]*k2[2];
    double s=( (double)G22*b1-(double)G12*b2)/det, t=((double)G11*b2-(double)G12*b1)/det;
    double hi=rho*nk2/nv+1e-9, hj=rho*nk1/nv+1e-9;
    ll i0=(ll)floor(s-hi), i1=(ll)ceil(s+hi), j0=(ll)floor(t-hj), j1=(ll)ceil(t+hj);
    int cnt=0; ll P1[2]={0,0},P2[2]={0,0}; int have2=0, nonc=0;
    for(ll i=i0;i<=i1;i++) for(ll jj=j0;jj<=j1;jj++){
      ll x=x0[0]+i*k1[0]+jj*k2[0], y=x0[1]+i*k1[1]+jj*k2[1], z=x0[2]+i*k1[2]+jj*k2[2];
      double n2=(double)(x*x+y*y+z*z);
      if(n2<r2){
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
  if(argc<3){ fprintf(stderr,"usage\n"); return 1; }
  const char*mode=argv[1];
  if(!strcmp(mode,"exact")||!strcmp(mode,"phi")){
    double r=atof(argv[2]); ll V2max=atoll(argv[3]); int isphi=!strcmp(mode,"phi");
    if(isphi) rs ^= (uint64_t)atoll(argv[4])*2654435761ULL;
    double r2=r*r; ll V=(ll)floor(sqrt((double)V2max))+1;
    ll nprim=0, nf=0; static ll hist[200000]; static ll histn[200000]; int HB=200000;
    ll maxv2=0; double sumj=0;
    for(ll a=-V;a<=V;a++) for(ll b=-V;b<=V;b++) for(ll c=-V;c<=V;c++){
      ll v2=a*a+b*b+c*c; if(v2==0||v2>V2max) continue;
      if(gcd3(gcd3(a,b),c)!=1) continue;
      nprim++;
      ll v[3]={a,b,c}, k1[3],k2[3],w[3]; basis(a,b,c,k1,k2,w); reduce(k1,k2);
      double G=r*sqrt((double)v2); ll m0=(ll)floor(G);
      double rr2=r2;
      if(isphi){ double phi=urand(); double Gn=(double)m0+phi; rr2=Gn*Gn/(double)v2; } /* same m0, random phase: effective radius */
      int jf,np; int f=facet_dir(rr2,m0,v,v2,k1,k2,w,&jf,&np);
      if(v2<HB) histn[v2]++;
      if(f){ nf++; if(v2<HB) hist[v2]++; if(v2>maxv2) maxv2=v2; sumj+=jf; }
    }
    double omega=4*M_PI*pow(r,1.5);
    printf("RES mode=%s r=%.6f V2max=%lld nprim=%lld f2=%lld f2/Omega=%.5f max_facet_v2=%lld mean_jfirst=%.3f\n",mode,r,V2max,nprim,nf,nf/omega,maxv2,nf?sumj/nf:0.0);
    /* histogram by v2 */
    for(ll q=1;q<HB&&q<=V2max;q++) if(hist[q]) printf("H %lld %lld %lld\n",q,hist[q],histn[q]);
    return 0;
  }
  if(!strcmp(mode,"shell")){
    double mu=atof(argv[2]); double T0=atof(argv[3]), T1=atof(argv[4]); rs^=(uint64_t)atoll(argv[5])*2654435761ULL; int N=atoi(argv[6]);
    ll V=(ll)ceil(T1)+1; ll nprim=0, nf=0, ntot=0; ll V2lo=(ll)ceil(T0*T0), V2hi=(ll)floor(T1*T1);
    double sumpts=0;
    for(ll a=-V;a<=V;a++) for(ll b=-V;b<=V;b++) for(ll c=-V;c<=V;c++){
      ll v2=a*a+b*b+c*c; if(v2<V2lo||v2>V2hi) continue;
      if(gcd3(gcd3(a,b),c)!=1) continue;
      nprim++;
      ll v[3]={a,b,c}, k1[3],k2[3],w[3]; basis(a,b,c,k1,k2,w); reduce(k1,k2);
      double r=mu*(double)v2;
      for(int pass=0;pass<N;pass++){
        ll m0=(ll)floor(urand()*(double)v2); double phi=urand();
        /* radius consistent with plane m0 at depth phi/|v|: r|v| = m0 + phi  -> but we want r = mu v2:
           use rr with rr*|v| = m0+phi only to fix geometry? No: keep r = mu v2 for the disc radii and
           realise the plane index by a shift: the disc radius of plane m0-j must be sqrt(2 r (j+phi)/|v| - ...).
           Implement: the planes' lattice cosets are m*w + L_v with m = m0 - j (random torsion phase),
           and the depth of plane m0-j is (j+phi)/|v|: rho^2 = r^2 - (r - (j+phi)/|v|)^2.
           facet_dir uses rho^2 = (r2 v2 - m^2)/v2, i.e. centre distance m/|v|: so pass an effective
           R2 = (m0+phi)^2/v2 (distance geometry) but with the ball's actual r the sections are
           rho^2 = 2 r delta - delta^2 (delta=(j+phi)/|v|): differs from (G^2 - m^2)/v2 = (2G(j+phi)-(j+phi)^2)/v2
           with G = m0+phi vs r|v| = mu v2^(3/2). Use a scaled geometry: we need rho^2 = 2 r delta - delta^2 exactly.
           Trick: facet_dir with R2eff and m such that (R2eff v2 - m^2)/v2 = 2 r (j+phi)/|v| - ((j+phi)/|v|)^2.
           Let Gv = r*|v| (real). Then choose plane index offset: use m' = Mbig - j where Mbig = floor(Gv) and phase phi,
           and the lattice coset index m = m0 - j for the point positions. So pass both. */
        ll Mbig=(ll)floor(r*sqrt((double)v2)); double Gv=(double)Mbig+phi; double R2eff=Gv*Gv/(double)v2;
        /* emulate: positions from m0-j, radii from Mbig-j.  Implement inline: */
        ll G11=dot(k1,k1), G12=dot(k1,k2), G22=dot(k2,k2);
        double det=(double)G11*(double)G22-(double)G12*(double)G12, nk1=sqrt((double)G11), nk2=sqrt((double)G22), nv=sqrt((double)v2);
        int f=0;
        for(int j=0;j<100000;j++){
          ll mr=Mbig-j; double rho2=(R2eff*(double)v2-(double)mr*(double)mr)/(double)v2; if(rho2<=0) break;
          double rho=sqrt(rho2); ll m=m0-j;
          ll x0[3]={m*w[0],m*w[1],m*w[2]}; double d[3]; for(int i=0;i<3;i++) d[i]=(double)m*(double)v[i]/(double)v2-(double)x0[i];
          double b1=d[0]*k1[0]+d[1]*k1[1]+d[2]*k1[2], b2=d[0]*k2[0]+d[1]*k2[1]+d[2]*k2[2];
          double s=((double)G22*b1-(double)G12*b2)/det, t=((double)G11*b2-(double)G12*b1)/det;
          double hi=rho*nk2/nv+1e-9, hj=rho*nk1/nv+1e-9;
          ll i0=(ll)floor(s-hi), i1=(ll)ceil(s+hi), j0=(ll)floor(t-hj), j1=(ll)ceil(t+hj);
          int cnt=0; ll P1[2]={0,0},P2[2]={0,0}; int have2=0,nonc=0;
          for(ll i=i0;i<=i1;i++) for(ll jj=j0;jj<=j1;jj++){
            /* in-plane offset from centre: y = x0 + i k1 + jj k2 - p ; |y|^2 < rho2 */
            double yx=(double)(x0[0]+i*k1[0]+jj*k2[0])-(double)m*(double)v[0]/(double)v2;
            double yy=(double)(x0[1]+i*k1[1]+jj*k2[1])-(double)m*(double)v[1]/(double)v2;
            double yz=(double)(x0[2]+i*k1[2]+jj*k2[2])-(double)m*(double)v[2]/(double)v2;
            if(yx*yx+yy*yy+yz*yz<rho2){
              if(cnt==0){P1[0]=i;P1[1]=jj;} else if(!have2){P2[0]=i;P2[1]=jj;have2=1;}
              else if(!nonc){ ll cr=(P2[0]-P1[0])*(jj-P1[1])-(P2[1]-P1[1])*(i-P1[0]); if(cr) nonc=1; }
              cnt++;
            }
          }
          if(cnt){ f=nonc; sumpts+=cnt; break; }
        }
        ntot++; nf+=f;
      }
    }
    double P=(double)nf/ntot;
    printf("RES mode=shell mu=%.4f T=[%.1f,%.1f) nprim=%lld N=%d P_facet=%.5f se=%.5f meanpts_first=%.3f\n",mu,T0,T1,nprim,N,P,sqrt(P*(1-P)/ntot),sumpts/ntot);
    return 0;
  }
    if(!strcmp(mode,"model")){
    double r=atof(argv[2]); ll V2max=atoll(argv[3]); rs^=(uint64_t)atoll(argv[4])*2654435761ULL; int N=atoi(argv[5]);
    ll V=(ll)floor(sqrt((double)V2max))+1; ll nprim=0, nf=0, ntot=0;
    for(ll a=-V;a<=V;a++) for(ll b=-V;b<=V;b++) for(ll c=-V;c<=V;c++){
      ll v2=a*a+b*b+c*c; if(v2==0||v2>V2max) continue;
      if(gcd3(gcd3(a,b),c)!=1) continue;
      nprim++;
      ll v[3]={a,b,c}, k1[3],k2[3],w[3]; basis(a,b,c,k1,k2,w); reduce(k1,k2);
      ll G11=dot(k1,k1), G12=dot(k1,k2), G22=dot(k2,k2);
      double det=(double)G11*(double)G22-(double)G12*(double)G12, nk1=sqrt((double)G11), nk2=sqrt((double)G22), nv=sqrt((double)v2);
      for(int pass=0;pass<N;pass++){
        ll m0=(ll)floor(urand()*(double)v2); double phi=urand();
        ll Mbig=(ll)floor(r*nv); double Gv=(double)Mbig+phi; double R2eff=Gv*Gv/(double)v2;
        int f=0;
        for(int j=0;j<100000;j++){
          ll mr=Mbig-j; double rho2=(R2eff*(double)v2-(double)mr*(double)mr)/(double)v2; if(rho2<=0) break;
          double rho=sqrt(rho2); ll m=m0-j;
          ll x0[3]={m*w[0],m*w[1],m*w[2]}; double d[3]; for(int i=0;i<3;i++) d[i]=(double)m*(double)v[i]/(double)v2-(double)x0[i];
          double b1=d[0]*k1[0]+d[1]*k1[1]+d[2]*k1[2], b2=d[0]*k2[0]+d[1]*k2[1]+d[2]*k2[2];
          double s=((double)G22*b1-(double)G12*b2)/det, t=((double)G11*b2-(double)G12*b1)/det;
          double hi=rho*nk2/nv+1e-9, hj=rho*nk1/nv+1e-9;
          ll i0=(ll)floor(s-hi), i1=(ll)ceil(s+hi), j0=(ll)floor(t-hj), j1=(ll)ceil(t+hj);
          int cnt=0; ll P1[2]={0,0},P2[2]={0,0}; int have2=0,nonc=0;
          for(ll i=i0;i<=i1;i++) for(ll jj=j0;jj<=j1;jj++){
            double yx=(double)(x0[0]+i*k1[0]+jj*k2[0])-(double)m*(double)v[0]/(double)v2;
            double yy=(double)(x0[1]+i*k1[1]+jj*k2[1])-(double)m*(double)v[1]/(double)v2;
            double yz=(double)(x0[2]+i*k1[2]+jj*k2[2])-(double)m*(double)v[2]/(double)v2;
            if(yx*yx+yy*yy+yz*yz<rho2){
              if(cnt==0){P1[0]=i;P1[1]=jj;} else if(!have2){P2[0]=i;P2[1]=jj;have2=1;}
              else if(!nonc){ ll cr=(P2[0]-P1[0])*(jj-P1[1])-(P2[1]-P1[1])*(i-P1[0]); if(cr) nonc=1; }
              cnt++;
            }
          }
          if(cnt){ f=nonc; break; }
        }
        ntot++; nf+=f;
      }
    }
    double omega=4*M_PI*pow(r,1.5); double F=(double)nf/N;
    printf("RES mode=model r=%.4f V2max=%lld nprim=%lld N=%d f2_model=%.1f f2/Omega=%.5f se=%.5f\n",r,V2max,nprim,N,F,F/omega,sqrt((double)nf)/N/omega);
    return 0;
  }
  return 1;
}
