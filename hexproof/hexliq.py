"""Liquid region proper: tau=1.2 and 1.8, faces with Im c between .2 and .8 of the half height (away from both arctic curves). Same formula as hexsurf.py. Block = face + 6 neighbours. Expectation: rms*sqrt N bounded, block means falling."""
from hexsurf import *
def job2(a):
    tau,t,N=a; h,D,inv=build(tau,t,N); E=[]
    for r in (.35,.45,.55,.65,.75):
        for ang in range(0,360,40):
            x=r*np.array([np.cos(np.radians(ang+120*k)) for k in range(3)]); f=[int(round(N*x[0])),int(round(N*x[1]))]; f.append(-sum(f))
            k,c=crit(h,N,f) if max(map(abs,f))<N-2 else ('',None)
            if k!='liquid' or not .2<c.imag/(tau/2)<.8: continue
            b=[]
            for g in ((0,0,0),(1,-1,0),(0,1,-1),(-1,0,1),(-1,1,0),(0,-1,1),(1,0,-1)):
                f2=tuple(np.add(f,g)); k2,c2=crit(h,N,f2,c)
                if k2=='liquid': b.append([md(delta(D,N,f2,i,j)-pred(h,N,c2,i,j)) for i in range(3) for j in range(3)])
            E.append(np.array(b))
    return a,len(E),np.sqrt(np.mean([np.mean(x**2) for x in E])),np.sqrt(np.mean([np.mean(x.mean(0)**2) for x in E]))
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex:
        for a,n,r,b in ex.map(job2,[(tau,.2,N) for N in (6,10,14,18,24,30) for tau in (1.2,1.8)]): print("tau,t,N",a,"faces",n,"rms %.4f rms*sqrt N %.3f block means %.4f"%(r,r*a[2]**.5,b),flush=True)
