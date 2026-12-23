"""(T'): the zero level line of F_0 that leaves c0 and reaches the inner oval starts in a direction whose straight continuation in the amoeba hits the hole. Scan over all branch points c0.
eta,g from branchmap.  al^2 = lim omega^2/(du^2 (u-c0)); level directions: (u-c0)^3 al^2 < 0.  margin = angle (degrees, in the amoeba plane) of the starting direction inside the visible cone; <0: (T') fails.
Which of the three directions reaches the oval: traced (omega imaginary)."""
import numpy as np,sys
from branchmap import BM,AL
R=np.array([[1,-1,0],[1,1,-2]])/np.sqrt([[2],[6]])
def data(s,c0,n=400):
    f=c0.real; x=(np.arange(n)+.5)/n; uo=x+1j*s.tau/2; e=s.t1(uo-f)/s.sq(uo,c0); w=np.real(e/e[np.argmax(abs(e))]); G=np.array([np.ones(n)]+[np.real(s.L(uo-a)-s.L(uo-f)) for a in AL]); gc=np.array([1.]+[s.L(c0-a)-s.L(c0-f) for a in AL]); A=np.array([gc.real,gc.imag,G@w/n]); A/=np.linalg.norm(A,axis=1)[:,None]; v=np.linalg.svd(A)[2][-1]
    g=lambda u: v[0]+sum(v[k+1]*(s.L(u-a)-s.L(u-f)) for k,a in enumerate(AL)); h=1e-5; d=lambda F,z:(F(z+h)-F(z-h))/(2*h)
    al2=s.t1(c0-f)**2*d(g,c0)**2/(d(s.t1,1e-12)*s.t1(c0-np.conj(c0))); om2=lambda u:s.t1(u-f)**2*g(u)**2/(s.t1(u-c0)*s.t1(u-np.conj(c0)))
    lp=np.array([s.L(c0-a) for a in AL]); l0=np.log(abs(np.array([s.t1(c0-a) for a in AL]))); ov=np.log(abs(np.array([s.t1(uo-a) for a in AL]))).T-l0
    H=ov@R.T; hc=H.mean(0); out=[]
    for m in range(3):
        du=np.exp(1j*(np.pi*(2*m+1)-np.angle(al2))/3); dw=R@np.real(lp*du); ang=(np.angle(H[:,0]+1j*H[:,1])-np.angle(dw[0]+1j*dw[1])+np.pi)%(2*np.pi)-np.pi; mid=np.angle(np.exp(1j*ang).mean()); r=(ang-mid+np.pi)%(2*np.pi)-np.pi; lo,hi=mid+r.min(),mid+r.max(); marg=np.degrees(min(-lo,hi)); 
        # trace
        u=c0+1e-3*du; dr=du; ok=0; st=min(.004,s.tau/250)
        for _ in range(3000):
            def dirn(z,dr): q=1j/np.sqrt(om2(z)); q/=abs(q); return q if (q*np.conj(dr)).real>0 else -q
            k1=dirn(u,dr); k2=dirn(u+st/2*k1,k1); u=u+st*k2; dr=k2
            if u.imag>=s.tau/2: ok=1;break
            if u.imag<=0: break
        out.append((ok,marg,np.degrees(hi-lo)))
    return out
if __name__=='__main__':
    for tau in map(float,sys.argv[1:]):
        s=BM(tau); mn=(9e9,);cnt={};fail=0;tot=0;oth=-9e9; near=[]
        for y in (.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.98):
            row=[]
            for x in np.arange(12)/36*1.+.0137:       # symmetry c->c+1/3
                o=data(s,x+1j*y*tau/2); r=[q for q in o if q[0]]; cnt[len(r)]=cnt.get(len(r),0)+1; tot+=1
                if len(r)==1: row.append(r[0][1]); fail+=r[0][1]<=0; mn=min(mn,(r[0][1],r[0][2],x,y)); oth=max(oth,max(q[1] for q in o if not q[0]))
            near.append((y,round(min(row),1) if row else None))
        print("RES tau",tau,"points",tot,"number of level lines reaching the oval",cnt,"| failures",fail,"| min margin %.2f deg (cone width %.1f) at x=%.3f, Im c0/(tau/2)=%.2f"%mn,"| largest margin of the other two %.1f"%oth,"| min margin by height",near,flush=True)
