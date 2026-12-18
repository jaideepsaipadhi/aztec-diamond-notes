// forward-mode d log Z through generalized-shuffling descent. Usage: f1ad n D < input
// input: WU[12][12], WV[12][12], then K lines: x1 y1 x2 y2 c_1..c_D
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int n,D,S; double *H,*V,*dH,*dV;
#define IX(x,y) (((x)+n+2)*S+((y)+n+2))
static int inV(int x,int y,int m){ return fabs(x-0.5)+fabs(y-0.5)<=m; }
int main(int argc,char**argv){
  n=atoi(argv[1]); D=atoi(argv[2]); S=2*n+6;
  double WU[12][12],WV[12][12];
  for(int i=0;i<12;i++)for(int j=0;j<12;j++) if(scanf("%lf",&WU[i][j])!=1) return 1;
  for(int i=0;i<12;i++)for(int j=0;j<12;j++) if(scanf("%lf",&WV[i][j])!=1) return 1;
  H=calloc(S*S,8);V=calloc(S*S,8);dH=calloc((size_t)S*S*D,8);dV=calloc((size_t)S*S*D,8);
  for(int x=-n-1;x<=n+1;x++)for(int y=-n-1;y<=n+1;y++){
    int xm=((x%12)+12)%12, ym=((y%12)+12)%12;
    H[IX(x,y)]=WU[xm][ym]; V[IX(x,y)]=WV[xm][ym]; }
  int x1,y1,x2,y2;
  while(scanf("%d %d %d %d",&x1,&y1,&x2,&y2)==4){
    for(int d=0;d<D;d++){ double c; if(scanf("%lf",&c)!=1) return 2;
      if(x2==x1+1) dH[(size_t)d*S*S+IX(x1,y1)]=c*H[IX(x1,y1)]; else dV[(size_t)d*S*S+IX(x1,y1)]=c*V[IX(x1,y1)]; } }
  double *dl=calloc(D,8);
  for(int m=n;m>=1;m--){
    for(int x=-m-1;x<=m;x++)for(int y=-m-1;y<=m;y++){
      if((((x+y)%2)+2)%2!=(m+1)%2) continue;
      if(!(inV(x,y,m)&&inV(x+1,y,m)&&inV(x,y+1,m)&&inV(x+1,y+1,m))) continue;
      int ib=IX(x,y), it=IX(x,y+1), il=IX(x,y), ir=IX(x+1,y);
      double al=H[ib],ga=H[it],be=V[il],de=V[ir]; double DP=al*ga+be*de;
      for(int d=0;d<D;d++){ size_t o=(size_t)d*S*S;
        double dal=dH[o+ib],dga=dH[o+it],dbe=dV[o+il],dde=dV[o+ir];
        double dDP=dal*ga+al*dga+dbe*de+be*dde; dl[d]+=dDP/DP;
        double D2=DP*DP;
        dH[o+ib]=(dga*DP-ga*dDP)/D2; dH[o+it]=(dal*DP-al*dDP)/D2;
        dV[o+il]=(dde*DP-de*dDP)/D2; dV[o+ir]=(dbe*DP-be*dDP)/D2; }
      H[ib]=ga/DP; H[it]=al/DP; V[il]=de/DP; V[ir]=be/DP; } }
  for(int d=0;d<D;d++) printf("%.15g\n",dl[d]);
  return 0; }
