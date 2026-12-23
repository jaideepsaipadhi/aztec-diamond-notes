"""Psi=c-lambda on the boundary of the gas region of O_1: Psi(th)=F_0(th)+x(th).(l(th)-l(c0)), x(th) from F_x'=F_x''=0 on the oval. Zeros of Psi = zeros of the Wronskian of (F_0,h1,h2), h=l-l(c0).
Counts sign changes of Psi on O_1 for all branch points c0 (scan), number of cusps (x'=0, i.e. zeros of F_x''' ), and, for each c0, extrema of Psi."""
import numpy as np,sys,collections
from branchmap import BM,AL
def run(s,c0,n=1024):
    f=c0.real; L=s.tau/2-c0.imag; t=(np.arange(300)+.5)/300; uv=c0+1j*L*t**2; w=2*t*L*1j/300; x=np.arange(n)/n; uo=c0.real+x+1j*s.tau/2
    e=s.t1(uo-f)/s.sq(uo,c0); ph=e[np.argmax(abs(e))]; wo=np.real(e/ph); G=np.array([np.ones(n)]+[np.real(s.L(uo-a)-s.L(uo-f)) for a in AL]); gc=np.array([1.]+[s.L(c0-a)-s.L(c0-f) for a in AL]); A=np.array([gc.real,gc.imag,G@wo/n]); A/=np.linalg.norm(A,axis=1)[:,None]; v=np.linalg.svd(A)[2][-1]
    g=lambda u: v[0]+sum(v[k+1]*(s.L(u-a)-s.L(u-f)) for k,a in enumerate(AL)); P=np.concatenate([uv,uo]); om=s.t1(P-f)/s.sq(P,c0)*g(P); I=(om[:300]*w).sum().real; d=om[300:].real; k=2j*np.pi*np.fft.fftfreq(n,1/n); 
    fft=np.fft.fft; ift=np.fft.ifft; dh=fft(d); dh[0]=0; dh[abs(np.fft.fftfreq(n,1/n))>150]=0; Fh=np.divide(dh,k,out=np.zeros(n,complex),where=k!=0); F=ift(Fh).real; F+=I-F[0]; der=lambda q,m: ift(fft(q)*k**m*(abs(np.fft.fftfreq(n,1/n))<150)).real
    l0=np.log(abs(np.array([s.t1(c0-a) for a in AL]))); h=np.log(abs(np.array([s.t1(uo-a) for a in AL])))-l0[:,None]; h1,h2=h[0]-h[2],h[1]-h[2]; F1,F2=der(F,1),der(F,2); a1,a2,b1,b2=der(h1,1),der(h1,2),der(h2,1),der(h2,2); D=a1*b2-a2*b1; x1=(-F1*b2+F2*b1)/D; x2=(-a1*F2+a2*F1)/D; Psi=F+x1*h1+x2*h2; F3=der(F,3)+x1*der(h1,3)+x2*der(h2,3)
    sc=lambda q:int((q*np.roll(q,1)<0).sum()); nm=np.abs(Psi).max(); return sc(Psi),sc(F3),sc(F),(D.min()*D.max()>0),abs(Psi).min()/nm,np.sort(abs(np.diff(Psi)))[0]
if __name__=='__main__':
    for tau in map(float,sys.argv[1:]):
        s=BM(tau); C=collections.Counter(); K=collections.Counter(); conv=True; ex={}
        for y in np.linspace(.04,.96,47):
            for xx in np.arange(40)/120+.0021:
                r=run(s,xx+.5j*y*tau); C[r[0],r[2]>0]+=1; K[r[1]]+=1; conv&=r[3]; ex.setdefault(r[0],(round(xx,3),round(y,3)))
        print("RES tau",tau,"c0 points",sum(C.values()),"| sign changes of Psi on O_1 (count, F_0 changes sign on O_1):",dict(C),"| cusps",dict(K),"| hole strictly convex",conv,"| example",ex,flush=True)
