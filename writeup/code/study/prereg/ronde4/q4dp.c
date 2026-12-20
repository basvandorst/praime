#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "q4dpoly.h"

static int m;
static int sz;
static long double *cur, *nxt;

static inline int idx(int P,int R,int U,int W){ return ((P*m + R)*m + U)*m + W; }

static long double irrcountl(int d){
  long double s=0;
  for(int e=1; e<=d; e++){
    if(d%e) continue;
    int mu=1, x=e;
    for(int q=2; q*q<=x; q++){
      if(x%q) continue;
      x/=q; if(x%q==0){ mu=0; break; } mu=-mu;
    }
    if(mu && x>1) mu=-mu;
    if(!mu) continue;
    s += (long double)mu * powl(2.0L,(long double)(d/e));
  }
  return s/(long double)d;
}

static long double s1of(int d){
  if(d==2) return 128.0L/81.0L;
  long double q = powl(2.0L,(long double)d);
  return 2.0L/(q-4.0L);
}
static long double s2of(int d){
  if(d==2) return -192.0L/81.0L;
  long double q = powl(2.0L,(long double)d);
  return -3.0L/(q-4.0L);
}

static long double binoml(long double nn, int k){
  long double r=1;
  for(int i=0;i<k;i++) r = r*(nn-(long double)i)/(long double)(i+1);
  return r;
}

static void dprun(int absmode){
  memset(cur,0,sizeof(long double)*sz);
  cur[idx(0,0,0,0)] = 1.0L;
  for(int d=2; d<=m-1; d++){
    long double I = irrcountl(d);
    int jmax = (m-1)/d;
    if((long double)jmax > I) jmax = (int)I;
    long double s1 = s1of(d), s2 = s2of(d);
    if(absmode){ if(s1<0) s1=-s1; if(s2<0) s2=-s2; }
    memset(nxt,0,sizeof(long double)*sz);
    for(int jp=0;jp<=jmax;jp++) for(int jr=0;jr<=jmax;jr++) for(int ju=0;ju<=jmax;ju++) for(int jw=0;jw<=jmax;jw++){
      int tot = jp+jr+ju+jw;
      if((long double)tot > I) continue;
      if(d==2 && tot!=1) continue;
      long double coef=1, rem=I;
      coef *= binoml(rem,jp); rem -= jp;
      coef *= binoml(rem,jr); rem -= jr;
      coef *= binoml(rem,ju); rem -= ju;
      coef *= binoml(rem,jw);
      for(int i=0;i<jp+jr+ju;i++) coef *= s1;
      for(int i=0;i<jw;i++) coef *= s2;
      if(coef==0.0L) continue;
      int dp=d*jp, dr=d*jr, du=d*ju, dw=d*jw;
      for(int P=0;P+dp<m;P++) for(int R=0;R+dr<m;R++) for(int U=0;U+du<m;U++) for(int W=0;W+dw<m;W++){
        long double v = cur[idx(P,R,U,W)];
        if(v==0.0L) continue;
        int nP=P+dp,nR=R+dr,nU=U+du,nW=W+dw;
        int mx=nP; if(nR>mx)mx=nR; if(nU>mx)mx=nU;
        if(mx+nW > m-1) continue;
        nxt[idx(nP,nR,nU,nW)] += coef*v;
      }
    }
    long double *t=cur; cur=nxt; nxt=t;
  }
}

int main(int argc, char **argv){
  int nlo = argc>1? atoi(argv[1]) : 8;
  int nhi = argc>2? atoi(argv[2]) : 27;

  long double lnC3 = 0, lnPhi = 0;
  {
    long double L2 = 28.0L/27.0L;
    lnPhi = logl(L2);
    for(int d=3; d<=400; d++){
      long double q = powl(2.0L,(long double)d);
      long double I = irrcountl(d);
      lnC3 += I*log1pl((-6.0L*q*q+4.0L*q-1.0L)/powl(q-1.0L,4.0L));
      lnPhi += I*log1pl((6.0L*q-3.0L)/((q-4.0L)*q*q));
    }
  }
  long double C3 = expl(lnC3), Phi = expl(lnPhi);
  printf("C3        = %.20Lg\n", C3);
  printf("Phi_inf   = %.20Lg\n", Phi);
  printf("64*C3*Phi = %.20Lg\n\n", 64.0L*C3*Phi);

  printf("%3s %26s %26s %12s %12s\n","n","Q4(n)","E(n)","band_rel","r2share");
  for(int n=nlo;n<=nhi;n++){
    m = n-2;
    sz = m*m*m*m;
    cur = malloc(sizeof(long double)*sz);
    nxt = malloc(sizeof(long double)*sz);
    if(!cur||!nxt){ printf("alloc fail\n"); return 1; }

    long double E=0, Ehi=0, Elo=0, PhiV=0, naive=0, r2abs=0, dgsum=0, r2c=0;
    for(int pass=0; pass<2; pass++){
      dprun(pass);
      long double accE=0, accHi=0, accLo=0, accPhi=0, accNaive=0;
      for(int P=0;P<m;P++) for(int R=0;R<m;R++) for(int U=0;U<m;U++) for(int W=0;W<m;W++){
        long double f = cur[idx(P,R,U,W)];
        if(f==0.0L) continue;
        int mp = m-W;
        int S = P+R+U;
        int e1=P,e2=R,e3=U,t;
        if(e1>e2){t=e1;e1=e2;e2=t;} if(e2>e3){t=e2;e2=e3;e3=t;} if(e1>e2){t=e1;e1=e2;e2=t;}
        int a1 = mp-R-U; if(a1<0) a1=0;
        int a2 = mp-P-U; if(a2<0) a2=0;
        int a3 = mp-P-R; if(a3<0) a3=0;
        long double degen = powl(2.0L,(long double)a1)+powl(2.0L,(long double)a2)+powl(2.0L,(long double)a3)-2.0L;
        long double mainv = powl(2.0L,(long double)(2*mp-S));
        long double Nc, Nhi, Nlo;
        if(e1+e2 <= mp){ Nc=mainv; Nhi=mainv; Nlo=mainv; }
        else {
          int dmax = e1+e2; if(S/2 < dmax) dmax = S/2;
          int dmin = e2;
          int bh = mp-dmin; if(bh<0) bh=0;
          int bl = mp-dmax; if(bl<0) bl=0;
          Nhi = powl(2.0L,(long double)bh);
          Nlo = powl(2.0L,(long double)bl);
          Nc  = Nlo;
        }
        accPhi += f*powl(2.0L,(long double)(-S-2*W));
        accE   += f*(Nc - mainv - degen);
        if(pass==0){ dgsum += f*(-degen); r2c += f*(Nc-mainv); }
        accHi  += f*(Nhi - mainv - degen);
        accLo  += f*(Nlo - mainv - degen);
        accNaive += f*(Nc - degen);
        if(pass==1) r2abs += f*(Nhi-Nlo);
      }
      if(pass==0){ E=accE; Ehi=accHi; Elo=accLo; PhiV=accPhi; naive=accNaive; }
    }
    long double two2m = powl(2.0L,(long double)(2*m));
    long double Etot = E - two2m*(Phi - PhiV);
    long double Q4 = 64.0L*C3*(two2m*Phi + Etot);
    long double Q4naive = 64.0L*C3*naive;
    long double bandrel = (r2abs*64.0L*C3)/fabsl(Q4);
    printf("%3d %26.16Lg %26.16Lg %12.3Lg %12.3Lg\n", n, Q4, Etot, bandrel, r2abs*64.0L*C3);
    printf("      degen=%.12Lg  r2cent=%.12Lg  invalid=%.12Lg  r2band=%.12Lg  naive=%.16Lg\n", dgsum, r2c, -two2m*(Phi-PhiV), r2abs, Q4naive);
    fflush(stdout);
    free(cur); free(nxt);
  }
  return 0;
}
