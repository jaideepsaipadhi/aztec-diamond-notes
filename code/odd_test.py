"""Vertex form of BN's shift for every size: e_c(n) = (n/6) V + C_colour - s_colour * u(D_{v(n)}),
v(n) = BN label of the diamond's corner vertex in the centred weights. Tested on all 12 measured classes."""
import numpy as np, pickle, itertools
U=pickle.load(open('abs_allv.pkl','rb'))
d=pickle.load(open('abs_curve.pkl','rb')); L=d['L']; E=lambda *k: sum(np.eye(10)[i] for i in k)
V=(-L@(2*E(9,0,1)-3*E(2,3)))
Em={0:(0.9531,0.1667),1:(0.9468,0.338),2:(0.3127,0.6977),3:(0.6667,0.8871),4:(0.9773,0.19),5:(0.9707,0.3626),
    6:(0.4173,0.8006),7:(0.5855,0.8051),8:(0.8948,0.1094),9:(0.077,0.4712),10:(0.4413,0.8242),11:(0.6091,0.829)}
def label(u,v):
    if (u+v)%2==0: a,b=(u-v)//2,(u+v)//2; return ('b',(a%3)*2+b%2)
    a,b=(u-1-v)//2,(u-1+v)//2; return ('w',(a%3)*2+b%2)
corners={'W0':lambda n:(-n+1,0),'W1':lambda n:(-n+1,1),'E0':lambda n:(n,0),'E1':lambda n:(n,1),
         'S0':lambda n:(0,-n+1),'S1':lambda n:(1,-n+1),'N0':lambda n:(0,n),'N1':lambda n:(1,n)}
wrap=lambda x:(x+.5)%1-.5
out=[]
for cn,cf in corners.items():
  for sw,sb in itertools.product((1,-1),repeat=2):
    for vs in (1,-1):
      res={'w':[],'b':[]}
      for r in range(12):
        n=96+r; col,idx=label(*cf(n)); s=sw if col=='w' else sb
        res[col].append(np.array(Em[r])-vs*n/6*V+s*U[(col,idx)])
      rms=[]
      for col in 'wb':
        A=np.array(res[col]); c=np.angle(np.exp(2j*np.pi*A).mean(0))/(2*np.pi); rms+=list(wrap(A-c).ravel())
      out.append((np.sqrt(np.mean(np.square(rms))),cn,sw,sb,vs))
out.sort(key=lambda t:t[0])
for o in out[:6]: print("rms %.4f corner %s sign_w %d sign_b %d vsign %d"%o)
