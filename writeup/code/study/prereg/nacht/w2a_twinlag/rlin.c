#include "common.h"
static int degp(u64 a){ return 63-__builtin_clzll(a); }
static u64 pmodp(u64 a,u64 p){ int dp=degp(p); while(a && degp(a)>=dp) a^=p<<(degp(a)-dp); return a; }
static u64 pmulp(u64 a,u64 b){ u64 r=0; while(b){ if(b&1) r^=a; b>>=1; a<<=1; } return r; }
static const char *DDIR;
static u64 *loadP(int n,u64 *cnt){ u64 M=1ull<<(n-2); char fn[256]; snprintf(fn,256,"%s/D_%d.bin",DDIR,n); FILE*f=fopen(fn,"rb");
  uint32_t *bits=malloc((M+31)/32*4); if(!f||fread(bits,4,(M+31)/32,f)!=(M+31)/32){fprintf(stderr,"D %d\n",n);exit(1);} fclose(f);
  u64 c=0; for(u64 u=0;u<M;u++) if(bits[u>>5]>>(u&31)&1) c++; u64 *P=malloc(c*8); c=0;
  for(u64 u=0;u<M;u++) if(bits[u>>5]>>(u&31)&1) P[c++]=(1ull<<n)^3^(u<<1)^(u<<2); free(bits); *cnt=c; return P; }
typedef struct { u64 f; int D; int nq; u64 q[8]; double w,phi; } Mod;
static Mod mods[20000]; static int nm;
static u64 pr[4000]; static int npr;
static void rec(int start,u64 f,int D,int nq,u64 *q,int T){
  if(nq>0){ Mod *m=&mods[nm++]; m->f=f; m->D=D; m->nq=nq; m->w=1; m->phi=1; for(int i=0;i<nq;i++){ m->q[i]=q[i]; double s=(double)(1ull<<degp(q[i])); m->w/=s-2; m->phi*=s-1; } }
  for(int i=start;i<npr;i++){ int e=degp(pr[i]); if(D+e>T) continue; q[nq]=pr[i]; rec(i+1,pmulp(f,pr[i]),D+e,nq+1,q,T); } }
int main(int argc,char**argv){ DDIR=argv[1]; const char *ad=argv[2]; int a=atoi(argv[3]), b=atoi(argv[4]), T=atoi(argv[5]);
  build_small(b-3);
  for(int e=2;e<=T;e++) for(u64 i=0;i<nirr[e];i++) pr[npr++]=irrlist[e][i];
  u64 qq[8]; rec(0,1,0,0,qq,T); fprintf(stderr,"moduli %d\n",nm);
  int ns[2]={a,b}; float *S=makeS(b-2); u64 Ma=1ull<<(a-2);
  static float *RL[2], *R[2];
  for(int s=0;s<2;s++){ int n=ns[s]; u64 I; u64 *P=loadP(n,&I);
    double **N=malloc(nm*sizeof(double*)); u64 *subidx=malloc(nm*8*256);
    for(int k=0;k<nm;k++){ N[k]=calloc(1ull<<mods[k].D,8); }
    for(u64 i=0;i<I;i++) for(int k=0;k<nm;k++) N[k][pmodp(P[i],mods[k].f)]+=1;
    for(int k=0;k<nm;k++){ double mu=(double)I/mods[k].phi; for(u64 x=0;x<(1ull<<mods[k].D);x++) if(N[k][x]>0||1) N[k][x]-=mu; }
    uint32_t *A=loadA(ad,n); double sa=0,ss=0; u64 M=1ull<<(n-2); for(u64 g=1;g<M;g++){ sa+=A[g]; ss+=S[g]; } double c=sa/ss;
    R[s]=malloc(Ma*4); RL[s]=malloc(Ma*4);
    for(u64 g=1;g<Ma;g++){ R[s][g]=(A[g]-c*S[g])/sqrt(c*S[g]);
      u64 h=pmulp(g,6); double L=0;
      for(int k=0;k<nm;k++){ Mod *m=&mods[k]; int cop=1; for(int i=0;i<m->nq;i++) if(pmodp(h,m->q[i])==0){cop=0;break;} if(!cop) continue;
        double prim=0; int nq=m->nq;
        for(int sub=1;sub<(1<<nq);sub++){ u64 fp=1; double ph=1; for(int i=0;i<nq;i++) if(sub>>i&1){ fp=pmulp(fp,m->q[i]); ph*=(double)((1ull<<degp(m->q[i]))-1); }
          int kk=-1; for(int j=0;j<nm;j++) if(mods[j].f==fp){kk=j;break;}
          int sgn=((nq-__builtin_popcount(sub))&1)?-1:1; prim+=sgn*ph*N[kk][pmodp(h,fp)]; }
        L+=((nq&1)?-1:1)*m->w*prim; }
      RL[s][g]=2*sqrt(c*S[g])/(double)I*L; }
    free(A); free(P); for(int k=0;k<nm;k++) free(N[k]); free(N);
  }
  double sxx[2]={0},sll[2]={0},sxl[2]={0},sx[2]={0},sl[2]={0}; double cab=0,clab=0,crr=0; double rr[2]={0},sr[2]={0}; double N=Ma-1;
  for(u64 g=1;g<Ma;g++) for(int s=0;s<2;s++){ double x=R[s][g],l=RL[s][g]; sx[s]+=x; sl[s]+=l; sxx[s]+=x*x; sll[s]+=l*l; sxl[s]+=x*l; }
  for(int s=0;s<2;s++){ double vx=sxx[s]/N-sx[s]*sx[s]/N/N, vl=sll[s]/N-sl[s]*sl[s]/N/N, cxl=sxl[s]/N-sx[s]*sl[s]/N/N;
    printf("n %d T %d varR %.4f varRlin %.4f cov(R,Rlin) %.4f slope R on Rlin %.3f corr %.4f\n",ns[s],T,vx,vl,cxl,cxl/vl,cxl/sqrt(vx*vl)); }
  double m0=sx[0]/N,m1=sx[1]/N,l0=sl[0]/N,l1=sl[1]/N; double a1=0,a2=0,a3=0,b1=0,b2=0,b3=0,e1=0,e2=0,e3=0,x01=0;
  for(u64 g=1;g<Ma;g++){ double x0=R[0][g]-m0,x1=R[1][g]-m1,y0=RL[0][g]-l0,y1=RL[1][g]-l1; double r0=x0-y0,r1=x1-y1;
    a1+=x0*x1; a2+=x0*x0; a3+=x1*x1; b1+=y0*y1; b2+=y0*y0; b3+=y1*y1; e1+=r0*r1; e2+=r0*r0; e3+=r1*r1; x01+=y0*y1; }
  printf("(%d,%d) corr R %.4f | cov R %.5f | cov Rlin %.5f corr Rlin %.4f | cov resid %.5f corr resid %.4f\n",a,b,a1/sqrt(a2*a3),a1/N,b1/N,b1/sqrt(b2*b3),e1/N,e1/sqrt(e2*e3));
  return 0; }
