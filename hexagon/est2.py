import numpy as np,pickle
def est(W,k):
    q=2/pickle.load(open(W+'_abs.pkl','rb'))['ImB']
    p=np.loadtxt('f_%s_%d_%d_%d.log'%(W,*k))[:,1]; K=len(p); s=np.r_[p,p,p]; k0=int(np.argmax(np.convolve(s,np.ones(15),'same')[K:2*K]))
    m=lambda j: sum(p[(k0+81*j+d)%K] for d in range(-40,41))
    Pm,P0,Pp=m(-1),m(0),m(1)
    e1=(1+np.log(Pp/P0)/(np.pi*q))/2; e2=-(1+np.log(Pm/P0)/(np.pi*q))/2; e3=np.log(Pp/Pm)/(4*np.pi*q)
    # weight by satellite size (error ~ contamination/P)
    ws=np.array([Pp,Pm]); es=np.array([e1,e2])
    return float(np.sum(ws**2*es)/np.sum(ws**2)), (e1,e2,e3)
