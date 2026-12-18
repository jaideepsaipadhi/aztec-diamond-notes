import numpy as np, sys
from abs_abel import integrate
ztent={7:-5.88052797,8:-0.11103062}
def abel_from(tent,P,R=1e5,M=4000,need=3):
    z0,w0=P; res=[]
    for th in np.linspace(0.1,2*np.pi-0.1,40):
        for bend in (0.0,0.5,-0.5,1.0,-1.0,1.5,-1.5,2.0,-2.0,3.0,-3.0):
            s=np.linspace(0,1,M); W0=R*np.exp(1j*th)
            path=np.exp(np.log(W0)*(1-s)+np.log(w0+0j)*s+1j*bend*np.sin(np.pi*s))
            I,zend,_=integrate(path, complex(ztent[tent]))
            if abs(zend-z0)<1e-6*max(1,abs(z0)):
                res.append(I.real%1)
                if len(res)>=need: return np.array(res)
    return np.array(res)
if __name__=="__main__":
    P=(complex(2.409),complex(-2.4767))
    from abs_abel import newton_z
    P=(newton_z(P[0],P[1]),P[1]); print(abel_from(8,P))
