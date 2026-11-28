import numpy as np, itertools, sys
from scipy.optimize import minimize
ImB=np.load('g44_ImB.npy'); Q=np.linalg.inv(ImB); v=np.load('g44_v.npy'); grads=[tuple(g) for g in np.load('g44_grads.npy')]
FAC=['right','top','bottom','center']; SLOPE={'right':(-1,0),'top':(0,1),'bottom':(0,-1),'center':(0,0)}
PTS=np.array(list(itertools.product(range(-2,3),repeat=5)))
MAPS={'id':lambda a,b:(a,b),'neg':lambda a,b:(-a,-b),'swap':lambda a,b:(b,a),'negswap':lambda a,b:(-b,-a)}
def obs(n):
    Z=np.load(f'g44_Z_n{n}.npy')            # [facet, K]
    R=np.round((Z-np.median(Z,1,keepdims=True))/4).astype(int)
    u,c=np.unique(R.T,axis=0,return_counts=True); return u,c
def fit(u,c,hidx):
    def nll(e):
        d=PTS-e; w=np.exp(-np.pi*np.einsum('ij,jk,ik->i',d,Q,d)); w/=w.sum()
        sub=PTS[:,hidx]; tab={}
        for row,wi in zip(map(tuple,sub),w): tab[row]=tab.get(row,0)+wi
        return -sum(cc*np.log(max(tab.get(tuple(uu),1e-300),1e-300)) for uu,cc in zip(u,c))
    best=None
    for st in itertools.product((0,0.5),repeat=4):
        e0=np.zeros(5); e0[list(hidx)]=st
        r=minimize(nll,e0,method='Nelder-Mead',options=dict(maxiter=4000,xatol=1e-4,fatol=1e-4))
        if best is None or r.fun<best.fun: best=r
    return best.x,best.fun
def main(ns):
  for mname,mp in MAPS.items():
      hidx=[]
      for f in FAC:
          s=SLOPE[f]; hidx.append(grads.index(mp(*s)))
      tot=0; es=[]
      for n in ns:
          u,c=obs(n); e,f=fit(u,c,hidx); tot+=f; es.append(e[hidx])
      es=np.array(es)
      dif=np.diff(es,axis=0)%1.0
      ang=np.angle(np.mean(np.exp(2j*np.pi*dif),0))/(2*np.pi)%1
      R=np.abs(np.mean(np.exp(2j*np.pi*dif),0))
      vv=v[hidx]
      print(mname,'holes',hidx,'-logL %.1f'%tot,'| measured drift/2 sizes',np.round(ang,4),'R',np.round(R,3))
      print('     candidates  v',np.round(vv%1,4),' v/2',np.round((vv/2)%1,4),' v/2+1/2',np.round((vv/2+.5)%1,4),' -v',np.round((-vv)%1,4))

if __name__=='__main__':
    main([int(a) for a in sys.argv[1:]])
