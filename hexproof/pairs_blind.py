"""PRE-REGISTERED. Two black and two white dents, all four (b,w) pairs CROSSING. Claim (Theorem J): E'e^{l h'}/E e^{l h} = det P_l(b_i,w_j)/det P_0(b_i,w_j) mod e^{l Z}, error e^{-kappa N};
large-N limit: shift moves by sum(s_w-s_b)/2 (Fay). Test: |log misfit| of the determinant formula falls from N=5 to 7 to 9 in every case and is < 2e-2 at N=9. No free parameter except the integer.
Configurations: A: blacks on n_1=N, whites on n_1=-N. B: blacks at the middle of n_1=N, n_2=N; whites at the middle of n_1=-N, n_2=-N."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from hp_hex import *
from twist import edges_cut
def conf(N):
    m=(N-1)//2; q=(N-1)//4
    return {"A":([(N,-m,1-N+m),(N,-m-q,1-N+m+q)],[(-N,m,N-1-m),(-N,m+q,N-1-m-q)]),"B":([(N,-m,1-N+m),(1-N+m,N,-m)],[(-N,m,N-1-m),(N-1-m,-N,m)])}
def job(a):
    tau,t,N,l=a; ctx.prec=420; h=HP(tau,t); B,W=region(N); K=kmat(h,N,B,W); f=arb(l).exp(); Kl=acb_mat(K)
    for i,j in edges_cut(W,B): Kl[i,j]=Kl[i,j]*f
    o={}; dt=lambda M:(M[0,0]*M[1,1]-M[0,1]*M[1,0]); md=lambda g:(g+l/2)%l-l/2
    for c,(bs,ws) in conf(N).items():
        ib=[B.index(b) for b in bs]; R=acb_mat([[int(W[k]==w) for w in ws] for k in range(len(W))]); X0=K.solve(R); X1=Kl.solve(R); s=lambda X:dt(acb_mat([[X[i,q] for q in range(2)] for i in ib])); ex=float((s(X1)/s(X0)).real); p=float((dt(approx(h,N,bs,ws,[(0,0,0)],-l))/dt(approx(h,N,bs,ws,[(0,0,0)],0))).real); o[c]=(ex,md(np.log(ex/p)),md(np.log(ex)))
    return o
if __name__=='__main__':
    P=((.3,.2),(.3,.45),(.45,.4),(.45,.1)); J=[(tau,t,N,.8) for tau,t in P for N in (5,7,9)]
    with ProcessPoolExecutor(2) as ex: R=dict(zip(J,ex.map(job,J)))
    for tau,t in P:
        for c in "AB": r=[R[tau,t,N,.8][c] for N in (5,7,9)]; print("tau",tau,"t",t,"config",c,"R",' '.join("%.4f"%x[0] for x in r),"| log misfit, formula",' '.join("%+.0e"%x[1] for x in r),"| no shift",' '.join("%+.0e"%x[2] for x in r))
