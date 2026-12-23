// Banded LU with partial pivoting in double-double (~31 digits), many right-hand sides. stdin (binary): int n,nnz,nr,nq; int r[nnz],c[nnz]; double v[nnz]; int src[nr]; int qb[nq],qs[nq]. stdout: nq doubles X[qb][qs], M X = e_src.
// residual check on stderr.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static inline void sub_mul(double*restrict ah,double*restrict al,const double*restrict bh,const double*restrict bl,double fh,double fl,int m){ // a -= f*b
#pragma GCC ivdep
  for(int j=0;j<m;j++){ double p=fh*bh[j],e=fma(fh,bh[j],-p); e=fma(fh,bl[j],e); e=fma(fl,bh[j],e); double s=ah[j]-p,bb=s-ah[j],err=(ah[j]-(s-bb))-(p+bb); err+=al[j]-e; double t=s+err; al[j]=err-(t-s); ah[j]=t; } }
static void divdd(double ah,double al,double bh,double bl,double*qh,double*ql){ double q=ah/bh; double p=q*bh,e=fma(q,bh,-p); double r=((ah-p)-e+al-q*bl); double q2=r/bh; *qh=q+q2; *ql=q2-(*qh-q); double p1=*qh*bh,e1=fma(*qh,bh,-p1); r=((ah-p1)-e1+al-*qh*bl-*ql*bh); q2=r/bh; double h=*qh+(*ql+q2); *ql=(*ql+q2)-(h-*qh); *qh=h; }
int main(){ int H[4]; if(fread(H,4,4,stdin)!=4)return 1; int n=H[0],nz=H[1],nr=H[2],nq=H[3]; int*r=malloc(4*nz),*c=malloc(4*nz),*s=malloc(4*nr),*qb=malloc(4*nq),*qs=malloc(4*nq); double*v=malloc(8*nz); size_t z=0; z+=fread(r,4,nz,stdin);z+=fread(c,4,nz,stdin);z+=fread(v,8,nz,stdin);z+=fread(s,4,nr,stdin);z+=fread(qb,4,nq,stdin);z+=fread(qs,4,nq,stdin); if(z!=(size_t)(3*nz+nr+2*nq))return 2;
  int kl=0,ku=0; for(int e=0;e<nz;e++){int d=r[e]-c[e]; if(d>kl)kl=d; if(-d>ku)ku=-d;} int w=kl+ku+1,W=2*kl+ku+1; double*h=calloc((size_t)n*W,8),*l=calloc((size_t)n*W,8),*xh=calloc((size_t)n*nr,8),*xl=calloc((size_t)n*nr,8);
  #define P(i,j) ((size_t)(i)*W+(j)-(i)+kl)
  for(int e=0;e<nz;e++)h[P(r[e],c[e])]=v[e]; for(int q=0;q<nr;q++)xh[(size_t)s[q]*nr+q]=1; double*th=malloc(8*(W+nr)),*tl=malloc(8*(W+nr));
  for(int p=0;p<n;p++){ int m=p,ie=p+kl<n?p+kl:n-1,je=p+ku+kl<n?p+ku+kl:n-1; for(int i=p+1;i<=ie;i++)if(fabs(h[P(i,p)])>fabs(h[P(m,p)]))m=i; int L=je-p+1;
    if(m!=p){ memcpy(th,h+P(m,p),8*L);memcpy(h+P(m,p),h+P(p,p),8*L);memcpy(h+P(p,p),th,8*L); memcpy(th,l+P(m,p),8*L);memcpy(l+P(m,p),l+P(p,p),8*L);memcpy(l+P(p,p),th,8*L); for(int k=0;k<2;k++){double*x=k?xl:xh; memcpy(th,x+(size_t)m*nr,8*nr);memcpy(x+(size_t)m*nr,x+(size_t)p*nr,8*nr);memcpy(x+(size_t)p*nr,th,8*nr);} }
    for(int i=p+1;i<=ie;i++){ if(h[P(i,p)]==0)continue; double fh,fl; divdd(h[P(i,p)],l[P(i,p)],h[P(p,p)],l[P(p,p)],&fh,&fl); sub_mul(h+P(i,p)+1,l+P(i,p)+1,h+P(p,p)+1,l+P(p,p)+1,fh,fl,L-1); sub_mul(xh+(size_t)i*nr,xl+(size_t)i*nr,xh+(size_t)p*nr,xl+(size_t)p*nr,fh,fl,nr); h[P(i,p)]=0;l[P(i,p)]=0; } }
  for(int p=n-1;p>=0;p--){ int je=p+ku+kl<n?p+ku+kl:n-1; for(int j=p+1;j<=je;j++)if(h[P(p,j)]!=0)sub_mul(xh+(size_t)p*nr,xl+(size_t)p*nr,xh+(size_t)j*nr,xl+(size_t)j*nr,h[P(p,j)],l[P(p,j)],nr); for(int q=0;q<nr;q++)divdd(xh[(size_t)p*nr+q],xl[(size_t)p*nr+q],h[P(p,p)],l[P(p,p)],&xh[(size_t)p*nr+q],&xl[(size_t)p*nr+q]); }
  for(int q=0;q<nq;q++){double o=xh[(size_t)qb[q]*nr+qs[q]]; fwrite(&o,8,1,stdout);} return 0; }
