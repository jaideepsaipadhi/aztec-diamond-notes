// self-contained: exact E[window-mean height] for the two facet windows, via forward-mode AD of log Z.
// usage: f1big n L  < WU(144) WV(144)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int n,S; double *H,*V,*dH,*dV; const int D=2;
#define IX(x,y) ((size_t)((x)+n+2)*S+((y)+n+2))
static int inV(int x,int y,int m){ return fabs(x-0.5)+fabs(y-0.5)<=m; }
int main(int argc,char**argv){
  n=atoi(argv[1]); int L=atoi(argv[2]); S=2*n+6; size_t SS=(size_t)S*S;
  double WU[12][12],WV[12][12];
  for(int i=0;i<144;i++) if(scanf("%lf",&WU[i/12][i%12])!=1) return 1;
  for(int i=0;i<144;i++) if(scanf("%lf",&WV[i/12][i%12])!=1) return 1;
  H=malloc(SS*8);V=malloc(SS*8);dH=calloc(SS*D,8);dV=calloc(SS*D,8);
  for(int x=-n-1;x<=n+1;x++)for(int y=-n-1;y<=n+1;y++){int a=((x%12)+12)%12,b=((y%12)+12)%12;H[IX(x,y)]=WU[a][b];V[IX(x,y)]=WV[a][b];}
  double A[2]={0,0}; long cnt[2];
  for(int d=0;d<D;d++){
    int cx=(d==0? n/3 : -(n/3)), cy=(d==0? n/4 : -(n/4));
    if(argc>=7){ cx=atoi(argv[3+2*d]); cy=atoi(argv[4+2*d]); }
    int X0=cx-L/2,X1=X0+L-1,Y0=cy-L/2,Y1=Y0+L-1; cnt[d]=(long)L*L;
    // vertical path along column 0 from row -n up to row y: up-step from (0,y') crosses H(0,y'+1)
    for(int yp=-n; yp<Y1; yp++){ long c=0; for(int fy=Y0;fy<=Y1;fy++) if(fy>yp) c+=L;
      if(!c) continue; int s=((0+yp+1)%2==0)?-1:1; A[d]+=c*s; dH[d*SS+IX(0,yp+1)]+=c*s*H[IX(0,yp+1)]; }
    // horizontal paths along each row fy from x=0 to fx
    for(int fy=Y0;fy<=Y1;fy++){
      if(X0>0){ for(int x=0;x<X1;x++){ long c=0; for(int fx=X0;fx<=X1;fx++) if(fx>x) c++;
          if(!c) continue; int s=(((x+1+fy)%2+2)%2==0)?1:-1; A[d]+=c*s; dV[d*SS+IX(x+1,fy)]+=c*s*V[IX(x+1,fy)]; } }
      else { for(int x=0;x>X0;x--){ long c=0; for(int fx=X0;fx<=X1;fx++) if(fx<x) c++;   // step left from (x,fy) = -(right step from x-1)
          if(!c) continue; int s=-((((x+fy)%2+2)%2==0)?1:-1); A[d]+=c*s; dV[d*SS+IX(x,fy)]+=c*s*V[IX(x,fy)]; } }
    } }
  double dl[2]={0,0};
  for(int m=n;m>=1;m--){
    for(int x=-m-1;x<=m;x++)for(int y=-m-1;y<=m;y++){
      if((((x+y)%2)+2)%2!=(m+1)%2) continue;
      if(!(inV(x,y,m)&&inV(x+1,y,m)&&inV(x,y+1,m)&&inV(x+1,y+1,m))) continue;
      size_t ib=IX(x,y), it=IX(x,y+1), il=IX(x,y), ir=IX(x+1,y);
      double al=H[ib],ga=H[it],be=V[il],de=V[ir],DP=al*ga+be*de,D2=DP*DP;
      for(int d=0;d<D;d++){ size_t o=d*SS; double dal=dH[o+ib],dga=dH[o+it],dbe=dV[o+il],dde=dV[o+ir];
        double dDP=dal*ga+al*dga+dbe*de+be*dde; dl[d]+=dDP/DP;
        dH[o+ib]=(dga*DP-ga*dDP)/D2; dH[o+it]=(dal*DP-al*dDP)/D2; dV[o+il]=(dde*DP-de*dDP)/D2; dV[o+ir]=(dbe*DP-be*dDP)/D2; }
      H[ib]=ga/DP; H[it]=al/DP; V[il]=de/DP; V[ir]=be/DP; } }
  double sg=(n%2)?-1:1;
  printf("%d %.12f %.12f\n",n,(A[0]-4*dl[0])/cnt[0]/4*sg,(A[1]-4*dl[1])/cnt[1]/4*sg);
  return 0; }
