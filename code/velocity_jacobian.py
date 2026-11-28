import sys; sys.path.insert(0,'/home/claude/aztec-diamond-notes/code')
import numpy as np, mpmath as mp
from divisor_t import roots_of
from abel_v import abel_data
from gas_g3 import ktorus
mp.mp.dps=25
W0=np.load('/home/claude/aztec-diamond-notes/code/g3_best_weights.npy')
holes=[(-0.55,0.01),(0.59,0.01),(1.74,0.01)]
def vel(W):
    wu=[[mp.mpf(float(x)) for x in q] for q in W[0]]; wv=[[mp.mpf(float(x)) for x in q] for q in W[1]]
    e=roots_of(wu,wv); A,B=abel_data(e); return -2*np.array(B,float)
def ronkin(W,N=64):
    a=2*np.pi*np.arange(N)/N; out=[]
    for r1,r2 in holes:
        s=0
        for al in a:
            for be in a:
                s+=np.log(abs(np.linalg.det(ktorus(np.exp(r1+1j*al),np.exp(r2+1j*be),W[0].tolist(),W[1].tolist()))))
        out.append(s/N**2)
    return np.array(out)
rng=np.random.default_rng(1); h=1e-4
v0=vel(W0); c0=ronkin(W0); print('v0',v0,'c0',c0)
DV=[];DC=[]
for t in range(6):
    d=rng.normal(size=W0.shape); W=W0*np.exp(h*d)
    DV.append((vel(W)-v0)/h); DC.append((ronkin(W)-c0)/h); print(t,np.round(DV[-1],5),np.round(DC[-1],5),flush=True)
DV=np.array(DV); DC=np.array(DC)
print('sing vals dv',np.linalg.svd(DV,compute_uv=False))
M,res,rk,sv=np.linalg.lstsq(DC,DV,rcond=None); print('fit dv=dc M residual',np.abs(DC@M-DV).max(),'rank dc',rk)
print('M',M)
np.save('/tmp/claude-0/-home-claude/aa50994d-36ac-59ef-9657-60ba4c5f2f26/scratchpad/jac.npy',np.array([DV,DC]))
