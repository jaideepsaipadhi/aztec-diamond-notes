// Limit model f(u)=sin3pi u + e cos pi(u-u0) + x1 cos2pi u + x2 sin2pi u, u in [0,2).
// Cusps: for each u solve f'=f''=0 for x (linear), cusp where f'''=0. Gap = |f(u_c) - extreme of the same type elsewhere|.
#include <stdio.h>
#include <math.h>
#define P M_PI
double e,u0;
void X(double u,double*x1,double*x2){ // f'=f''=0
  double a1=-2*P*sin(2*P*u),b1=2*P*cos(2*P*u),r1=-(3*P*cos(3*P*u)-e*P*sin(P*(u-u0)));
  double a2=-4*P*P*cos(2*P*u),b2=-4*P*P*sin(2*P*u),r2=-(-9*P*P*sin(3*P*u)-e*P*P*cos(P*(u-u0)));
  double det=a1*b2-a2*b1; *x1=(r1*b2-r2*b1)/det; *x2=(a1*r2-a2*r1)/det;}
double f(double u,double x1,double x2){return sin(3*P*u)+e*cos(P*(u-u0))+x1*cos(2*P*u)+x2*sin(2*P*u);}
double f3(double u){double x1,x2;X(u,&x1,&x2);return -27*P*P*P*cos(3*P*u)+e*P*P*P*sin(P*(u-u0))+8*P*P*P*(x1*sin(2*P*u)-x2*cos(2*P*u));}
int S(){int c=0,N=20000;double p=f(0,0,0);for(int i=1;i<=N;i++){double q=f(2.0*i/N,0,0);if((p>0)!=(q>0))c++;p=q;}return c;}
int main(){double worst=9,we=0,wu=0;long nc=0,nf=0;
 for(int iu=0;iu<=60;iu++){u0=iu/180.0;
  for(e=0;e<4;e+=0.01){ if(S()!=6) break;
   int M=8000; double pv=f3(0);
   for(int i=1;i<=M;i++){double u=2.0*i/M,qv=f3(u); if((pv>0)!=(qv>0)){
     double lo=u-2.0/M,hi=u; for(int k=0;k<60;k++){double m=(lo+hi)/2; if((f3(lo)>0)==(f3(m)>0))lo=m; else hi=m;}
     double uc=(lo+hi)/2,x1,x2; X(uc,&x1,&x2); double g=f(uc,x1,x2);
     // type: sign of f'''' via finite difference of f at uc
     double s4=81*pow(P,4)*sin(3*P*uc)+e*pow(P,4)*cos(P*(uc-u0))-16*pow(P,4)*(x1*cos(2*P*uc)+x2*sin(2*P*uc)); int ismin=s4>0;
     double ext=ismin?1e9:-1e9;
     for(int j=0;j<4000;j++){double v=2.0*j/4000; double tt=fmod(v-uc+4,2), dst=tt<2-tt?tt:2-tt; if(dst<0.08) continue;
       double a=f(v-0.0005,x1,x2),b=f(v,x1,x2),c=f(v+0.0005,x1,x2);
       if(ismin && b<=a&&b<=c && b<ext) ext=b; if(!ismin && b>=a&&b>=c && b>ext) ext=b;}
     if(fabs(ext)>1e8){nf++; if(nf<4) printf("no other extremum: e=%.2f u0=%.4f uc=%.4f\n",e,u0,uc); pv=qv; continue;} double gap=ismin?g-ext:ext-g; nc++; if(gap<worst){worst=gap;we=e;wu=u0;}}
     pv=qv;}}}
 printf("not found %ld, cusps checked %ld, smallest gap %.6f at e=%.2f u0=%.4f\n",nf,nc,worst,we,wu);}
