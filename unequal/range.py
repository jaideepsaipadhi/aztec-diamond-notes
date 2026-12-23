"""How far from regular? sides (1,1,1+rho)N: A=(N+d,N,N), B=(N,N+d,N), d=rho N. Error of the formula at f0 against N, and three indicators from the inner oval: sign changes of log|R(u)/R(u+1)|, number of critical points of log|R| (gas at f0 iff 6), gap = lowest maximum - highest minimum.
Stated before the run: error decays exponentially iff six critical points at f0 (gap>0)."""
from blind import *
def ind(h,A,B,N):
    u=(np.arange(6000)+.37)/3000+1j*h.tau/2; L=lambda u:sum(A[k]*np.log(abs(h.Eh(p[k],u)))-B[k]*np.log(abs(h.Eh(q[k],u))) for k in range(3))/N; F=L(u); G=F-np.roll(F,3000); sc=int((G*np.roll(G,1)<0).sum()); mx=(F>np.roll(F,1))&(F>np.roll(F,-1)); mn=(F<np.roll(F,1))&(F<np.roll(F,-1)); return sc,int(mx.sum()+mn.sum()),(F[mx].min()-F[mn].max()) 
red=lambda v:v-round(v)
for tau,t in ((.45,.1),(.7,.1)):
    h=Hx(tau,t); reg={}
    for num in (0,1,2,3,4,6):
        o=[]
        for N in (6,9,12,15):
            if num*N%6: 
                if num*N%6!=0 and num%2==1 and N%2==1: continue
            d=num*N//6; A=(N+d,N,N);B=(N,N+d,N); E=logdet(h,A,B,LS); 
            if 'C' not in reg: 
                E0=logdet(h,(15,)*3,(15,)*3,LS); reg['C']=E0/pred(h,red(zz(t,(15,)*3,(15,)*3)),-1)
            r=E/reg['C']/pred(h,red(zz(t,A,B)),-1); o.append("N=%d %.1e"%(N,min(abs(r/np.exp(m*LS)-1).max() for m in range(-60,61))))
        print("RES tau",tau,"d/N %.3f"%(num/6),"sign changes %d, critical points %d, gap %.4f |"%ind(h,A,B,N)," ".join(o),flush=True)
