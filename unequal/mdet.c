// as qdet.c with MPFR numbers (argument: bits)
#include <stdio.h>
#include <stdlib.h>
#include <mpfr.h>
int main(int ac,char**av){ int B=ac>1?atoi(av[1]):300; int h[3]; if(fread(h,4,3,stdin)!=3) return 1; int n=h[0],z=h[1],nl=h[2]; int*r=malloc(4*z),*c=malloc(4*z); double*v=malloc(8*z),*co=malloc(8*z),*l=malloc(8*nl);
 size_t k=fread(r,4,z,stdin)+fread(c,4,z,stdin)+fread(v,8,z,stdin)+fread(co,8,z,stdin)+fread(l,8,nl,stdin); (void)k; int lo=0,up=0; for(int i=0;i<z;i++){ int d=c[i]-r[i]; if(d>up)up=d; if(-d>lo)lo=-d; } int W=2*lo+up+1; double*out=calloc(2*nl,8);
 #pragma omp parallel for schedule(dynamic)
 for(int q=0;q<nl;q++){ int H=lo+1; mpfr_t*A=malloc((size_t)H*W*sizeof(mpfr_t)); for(long i=0;i<(long)H*W;i++){ mpfr_init2(A[i],B); mpfr_set_zero(A[i],1);} mpfr_t**R=malloc(H*sizeof(void*)); for(int i=0;i<H;i++)R[i]=A+(size_t)i*W;  // R[i]: row j+i, entry t = column j+t
  int*st=calloc(n+1,sizeof(int)),*ix=malloc(z*sizeof(int)); for(int i=0;i<z;i++)st[r[i]+1]++; for(int i=0;i<n;i++)st[i+1]+=st[i]; int*f=malloc(n*sizeof(int)); for(int i=0;i<n;i++)f[i]=st[i]; for(int i=0;i<z;i++)ix[f[r[i]]++]=i;
  mpfr_t e,x,ld; mpfr_inits2(B,e,x,ld,(mpfr_ptr)0); mpfr_set_zero(ld,1); int s=1;
  #define LOAD(slot,row,j) if((row)<n) for(int a=st[row];a<st[(row)+1];a++){ int I_=ix[a]; mpfr_set_d(e,l[q],MPFR_RNDN); mpfr_mul_d(e,e,co[I_],MPFR_RNDN); mpfr_exp(e,e,MPFR_RNDN); mpfr_mul_d(e,e,v[I_],MPFR_RNDN); mpfr_add(R[slot][c[I_]-(j)],R[slot][c[I_]-(j)],e,MPFR_RNDN); }
  for(int i=0;i<H;i++) LOAD(i,i,0)
  for(int j=0;j<n;j++){ int m=n-j<H?n-j:H,p=0; for(int i=1;i<m;i++) if(mpfr_cmpabs(R[i][0],R[p][0])>0)p=i; if(p){ s=-s; mpfr_t*t=R[0];R[0]=R[p];R[p]=t; }
   if(mpfr_sgn(R[0][0])<0)s=-s; mpfr_abs(x,R[0][0],MPFR_RNDN); mpfr_log(x,x,MPFR_RNDN); mpfr_add(ld,ld,x,MPFR_RNDN);
   for(int i=1;i<m;i++){ if(!mpfr_zero_p(R[i][0])){ mpfr_div(x,R[i][0],R[0][0],MPFR_RNDN); for(int t=1;t<W;t++) if(!mpfr_zero_p(R[0][t])) { mpfr_mul(e,x,R[0][t],MPFR_RNDN); mpfr_sub(R[i][t],R[i][t],e,MPFR_RNDN); } }
     for(int t=1;t<W;t++) mpfr_swap(R[i][t-1],R[i][t]); mpfr_set_zero(R[i][W-1],1); }
   mpfr_t*t0=R[0]; for(int i=1;i<H;i++)R[i-1]=R[i]; R[H-1]=t0; for(int t=0;t<W;t++)mpfr_set_zero(t0[t],1); LOAD(H-1,j+H,j+1) }
  out[2*q]=mpfr_get_d(ld,MPFR_RNDN); out[2*q+1]=s; }
 fwrite(out,8,2*nl,stdout); return 0; }
