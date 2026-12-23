"""The tips of the interface cells at x=0. phi = al s^3 + be s^2 near c0 (s^2=u-c0), be = sum v_l l_l'(c0); lam>c+ iff Re(be^3/al^2)<0: three sectors, each with an isolated q_k.
Sector k carries local terms of O_j iff the maximum of F_0 on O_j lies in the component of q_k (level just above 0).
Weight along an interface in direction v (phi close to lam=x.l(c0)): possible iff  min_{O} v.l < v.l(c0) < max_{O} v.l.  Printed for each bad sector: fraction of its directions that satisfy this."""
from localtop import *
for tau,a in [(.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.65,(1.5,1.5,1.)),(.5,(1.375,1.375,1.)),(.4,(2.5,2.,1.5)),(.3,(1.5,1.5,1.)),(.8,(2.,2.,1.)),(.5,(1.9,1.6,1.2))]:
    try: S=Lev(tau,a)
    except IndexError: print("RES tau",tau,"a",a,"below threshold"); continue
    graph(S); g=S.g; c0=S.c0; e=1e-5; lp=np.array([(np.log(g.t1(c0-b+e))-np.log(g.t1(c0-b-e)))/(2*e) for b in AL]); l0=np.array([np.log(abs(g.t1(c0-b))) for b in AL]); L=S.l[:,-1,:]
    _,D,ee=S.P; rat=g.t4(c0-D-ee)*g.t4(c0-D+ee)/np.prod([g.t1(c0-b) for b in AL]); al2=4/9*S.C**2*(g.t1(e)-g.t1(-e))/(2*e)*g.t1(c0-np.conj(c0))*rat**2
    F=S.F((0,0,0)); com=[comp(S,-F,-.02,S.mark['q',k]) for k in range(3)]; own=[]
    for j in (0,1): t=int(F[j][-1].argmax()); own.append([k for k in range(3) if com[k][j,S.ny,t]])
    sec={}
    for ph in np.linspace(0,2*np.pi,721)[:-1]:
        v=np.cos(ph)*np.array([1,-1,0])/2**.5+np.sin(ph)*np.array([1,1,-2])/6**.5; be=v@lp
        w=(be**3/al2).real/abs(be**3/al2)
        if w>=0: continue
        u=c0+.06*(be**2/al2)/abs(be**2/al2); r=int(np.clip(round(u.imag/(tau/2)*S.ny),0,S.ny)); cidx=int(round(((u.real-c0.real)%1)*S.nx-.5))%S.nx; sh=0 if F[0][r,cidx]>0 else 1; k=[k for k in range(3) if com[k][sh,r,cidx]]; k=k[0] if k else -1
        q=v@L; sec.setdefault(k,[]).append((round(np.degrees(ph),1),q.min()<v@l0<q.max(),v,-w))
    print("RES tau",tau,"a",a,"c0 %.3f+%.3fi"%(c0.real,c0.imag),"max of O_1,O_2 at x=0 belongs to q",own)
    for k,z in sorted(sec.items()): b=[j+1 for j in (0,1) if own[j]==[k]]; mid=max(z,key=lambda t:t[3]); print("RES     sector q_%d (%d directions, middle v=%s)"%(k,len(z),np.round(mid[2],2)),"carries local terms of oval",b,"| weight possible for %.0f%% of the directions, in the middle: %s"%(100*np.mean([t[1] for t in z]),mid[1]))
