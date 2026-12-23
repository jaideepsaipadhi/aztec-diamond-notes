// usage: band prec < input ; input: N nnz ; lines "k b v" (white row k, black col b) ; then w0 w1 b0 b1. Output: per entry the 4 products row_x[k]*v*col_y[b]/col_y[b_x], then the corner cross ratio.
#include <stdio.h>
#include <stdlib.h>
#include <mpfr.h>
int N; typedef struct{int kl,ku,w;mpfr_t*a;}Band;
#define A(B,i,j) ((B)->a[(size_t)(i)*(B)->w+((j)-(i)+(B)->kl)])
static void solve(int nnz,int*r,int*c,double*v,int tr,int*src,mpfr_t*X){ // solves M X = e_src for two rhs
  int kl=0,ku=0; for(int e=0;e<nnz;e++){int i=tr?c[e]:r[e],j=tr?r[e]:c[e]; if(i-j>kl)kl=i-j; if(j-i>ku)ku=j-i;}
  Band B={kl,ku+kl,2*kl+ku+1,0}; size_t sz=(size_t)N*B.w; B.a=malloc(sz*sizeof(mpfr_t)); for(size_t q=0;q<sz;q++){mpfr_init(B.a[q]);mpfr_set_zero(B.a[q],1);}
  for(int e=0;e<nnz;e++){int i=tr?c[e]:r[e],j=tr?r[e]:c[e]; mpfr_set_d(A(&B,i,j),v[e],MPFR_RNDN);}
  for(int q=0;q<2*N;q++)mpfr_set_zero(X[q],1); for(int s=0;s<2;s++)mpfr_set_ui(X[2*src[s]+s],1,MPFR_RNDN);
  mpfr_t f,t; mpfr_init(f);mpfr_init(t);
  for(int p=0;p<N;p++){int m=p; for(int i=p+1;i<N&&i<=p+kl;i++) if(mpfr_cmpabs(A(&B,i,p),A(&B,m,p))>0)m=i; int je=p+B.ku; if(je>=N)je=N-1;
    if(m!=p){for(int j=p;j<=je;j++)mpfr_swap(A(&B,m,j),A(&B,p,j)); for(int s=0;s<2;s++)mpfr_swap(X[2*m+s],X[2*p+s]);}
    for(int i=p+1;i<N&&i<=p+kl;i++){ if(mpfr_zero_p(A(&B,i,p)))continue; mpfr_div(f,A(&B,i,p),A(&B,p,p),MPFR_RNDN); for(int j=p+1;j<=je;j++) if(!mpfr_zero_p(A(&B,p,j))){mpfr_mul(t,f,A(&B,p,j),MPFR_RNDN);mpfr_sub(A(&B,i,j),A(&B,i,j),t,MPFR_RNDN);}
      for(int s=0;s<2;s++){mpfr_mul(t,f,X[2*p+s],MPFR_RNDN);mpfr_sub(X[2*i+s],X[2*i+s],t,MPFR_RNDN);} } }
  for(int p=N-1;p>=0;p--)for(int s=0;s<2;s++){int je=p+B.ku;if(je>=N)je=N-1; for(int j=p+1;j<=je;j++){mpfr_mul(t,A(&B,p,j),X[2*j+s],MPFR_RNDN);mpfr_sub(X[2*p+s],X[2*p+s],t,MPFR_RNDN);} mpfr_div(X[2*p+s],X[2*p+s],A(&B,p,p),MPFR_RNDN);}
  for(size_t q=0;q<sz;q++)mpfr_clear(B.a[q]); free(B.a);}
int main(int ac,char**av){ mpfr_set_default_prec(atoi(av[1])); int nnz; if(scanf("%d %d",&N,&nnz)!=2)return 1; int*r=malloc(4*nnz),*c=malloc(4*nnz); double*v=malloc(8*nnz); for(int e=0;e<nnz;e++)if(scanf("%d %d %lf",r+e,c+e,v+e)!=3)return 1; int w[2],b[2]; if(scanf("%d %d %d %d",w,w+1,b,b+1)!=4)return 1;
  mpfr_t*X=malloc(2*N*sizeof(mpfr_t)),*Y=malloc(2*N*sizeof(mpfr_t)); for(int q=0;q<2*N;q++){mpfr_init(X[q]);mpfr_init(Y[q]);}
  solve(nnz,r,c,v,0,w,X); solve(nnz,r,c,v,1,b,Y); mpfr_t t,u; mpfr_init(t);mpfr_init(u);
  for(int e=0;e<nnz;e++){for(int x=0;x<2;x++)for(int y=0;y<2;y++){mpfr_mul(t,Y[2*r[e]+x],X[2*c[e]+y],MPFR_RNDN);mpfr_mul_d(t,t,v[e],MPFR_RNDN);mpfr_div(t,t,X[2*b[x]+y],MPFR_RNDN);printf("%.17g ",mpfr_get_d(t,MPFR_RNDN));}printf("\n");}
  mpfr_mul(t,X[2*b[0]],X[2*b[1]+1],MPFR_RNDN);mpfr_mul(u,X[2*b[0]+1],X[2*b[1]],MPFR_RNDN);mpfr_div(t,t,u,MPFR_RNDN);printf("%.17g\n",mpfr_get_d(t,MPFR_RNDN)); }
