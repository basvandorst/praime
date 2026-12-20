s=open('fqr.c').read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a,s.count(a))
    s=s.replace(a,b)
rep("static int q,n; static u64 N; static u64 pw[40];",
"""static int q,n; static u64 N; static u64 pw[40];
static int fp,fm; static unsigned char ADD[64][64],SUB[64][64],MUL[64][64]; static int DELTA[64];
static void field_init(void){
  int red[4]={0,0,0,0}; fp=q; fm=1;
  if(q==9){fp=3;fm=2;red[0]=2;} else if(q==25){fp=5;fm=2;red[0]=2;} else if(q==27){fp=3;fm=3;red[0]=1;red[1]=1;} else if(q==49){fp=7;fm=2;red[0]=6;}
  for(int a=0;a<q;a++) for(int b=0;b<q;b++){ int x[4],y[4],z[8]; int ta=a,tb=b; for(int i=0;i<4;i++){x[i]=ta%fp;ta/=fp;y[i]=tb%fp;tb/=fp;} 
    int sa=0,sb=0,mul=1; for(int i=0;i<fm;i++){ sa+=((x[i]+y[i])%fp)*mul; sb+=((x[i]-y[i]+fp)%fp)*mul; mul*=fp; } ADD[a][b]=sa; SUB[a][b]=sb;
    for(int i=0;i<8;i++) z[i]=0; for(int i=0;i<fm;i++) for(int j=0;j<fm;j++) z[i+j]=(z[i+j]+x[i]*y[j])%fp;
    for(int d=2*fm-2;d>=fm;d--){ int c=z[d]; z[d]=0; for(int i=0;i<fm;i++) z[d-fm+i]=(z[d-fm+i]+c*red[i])%fp; }
    int mm=0; mul=1; for(int i=0;i<fm;i++){ mm+=z[i]*mul; mul*=fp; } MUL[a][b]=mm; }
  for(int a=0;a<q;a++) DELTA[a]=SUB[(a+1)%q][a];
}""")
rep("for(int k=0;k<=dp;k++){ int o=pr[i+k], w=o+pd[k]; if(w>=q) w-=q; pr[i+k]=w;",
    "int dl=DELTA[cnt[i]]; for(int k=0;k<=dp;k++){ int o=pr[i+k], w=ADD[o][MUL[dl][pd[k]]]; pr[i+k]=w;")
# fft over Z_fp^(fm*n)
rep("""  for(int k=0;k<n;k++){ u64 s=pw[k], blk=s*q;
    for(u64 b=0;b<N;b+=blk) for(u64 o=b;o<b+s;o++){
      for(int j=0;j<q;j++){ xr[j]=re[o+j*s]; xi[j]=im[o+j*s]; }
      for(int m=0;m<q;m++){ double ar=0,ai=0; for(int j=0;j<q;j++){ int e=(j*m)%q;""",
"""  u64 s=1; for(int k=0;k<n*fm;k++,s*=fp){ u64 blk=s*fp;
    for(u64 b=0;b<N;b+=blk) for(u64 o=b;o<b+s;o++){
      for(int j=0;j<fp;j++){ xr[j]=re[o+j*s]; xi[j]=im[o+j*s]; }
      for(int m=0;m<fp;m++){ double ar=0,ai=0; for(int j=0;j<fp;j++){ int e=(j*m)%fp;""")
rep("static double cw[16],sw[16];","static double cw[64],sw[64];")
rep("  double xr[16],xi[16];","  double xr[64],xi[64];")
rep("for(int x=0;x<=dd;x++) for(int y=0;y<=d;y++) tmp[x+y]=(tmp[x+y]+ed[x]*pd[y])%q;",
    "for(int x=0;x<=dd;x++) for(int y=0;y<=d;y++) tmp[x+y]=ADD[tmp[x+y]][MUL[ed[x]][pd[y]]];")
rep("  for(int j=0;j<q;j++){ cw[j]=cos(2*M_PI*j/q); sw[j]=sin(2*M_PI*j/q); }",
    "  field_init(); for(int j=0;j<fp;j++){ cw[j]=cos(2*M_PI*j/fp); sw[j]=sin(2*M_PI*j/fp); }")
rep("  int inv2=(q+1)/2;","  int inv2=0; for(int a=1;a<q;a++) if(MUL[a][ADD[1][1]]==1) inv2=a;")
rep("o+=((t%q)*inv2%q)*pw[k];","o+=(u64)MUL[inv2][t%q]*pw[k];")
rep("a+=(u64)((dx[k]+dy[k])%q)*pw[k]; s+=(u64)((dx[k]-dy[k]+q)%q)*pw[k];",
    "a+=(u64)ADD[dx[k]][dy[k]]*pw[k]; s+=(u64)SUB[dx[k]][dy[k]]*pw[k];")
rep("y+=(u64)((dg[k]*c)%q)*pw[k];","y+=(u64)MUL[c][dg[k]]*pw[k];",3)
open('fqg.c','w').write(s)
